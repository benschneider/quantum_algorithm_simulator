//! Uncapped column MPS with consecutive logical wires paired into each site.
use nalgebra::{DMatrix, DVector};
use num_complex::Complex64 as C;
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Param},
};
use rand::{rngs::StdRng, Rng, SeedableRng};

#[allow(dead_code)]
mod tensors {
    include!("../sycamore_mps/chain.rs");
}
pub use tensors::ColumnMps;

// Alternate the within-site digit order so the two wires straddling each
// nearest-neighbour cut occupy matching legs. No gate or SWAP is added.
fn bit(wire: usize) -> usize {
    (wire % 2) ^ ((wire / 2) % 2)
}

// Matrix operands follow the adapter's native rung or left-to-right leg order.
fn adjacent(s: &mut ColumnMps, left: usize, matrix: &DMatrix<C>) {
    if left % 2 == 0 {
        s.apply_rung(left / 2, matrix);
    } else {
        s.apply_leg(left / 2, bit(left), matrix).unwrap();
    }
}

pub fn evolve(circuit: &Circuit) -> ColumnMps {
    let n = circuit.num_qubits;
    assert!(n > 0 && n <= 64 && n % 2 == 0);
    let mut s = ColumnMps::new(n / 2);
    let h = C::from(std::f64::consts::FRAC_1_SQRT_2);
    let h = DMatrix::from_row_slice(2, 2, &[h, h, h, -h]);
    let x = DMatrix::from_row_slice(2, 2, &[C::ZERO, C::ONE, C::ONE, C::ZERO]);
    let mut cz = DMatrix::identity(4, 4);
    cz[(3, 3)] = -C::ONE;
    let mut cx = DMatrix::identity(4, 4);
    cx.swap_rows(2, 3);
    let mut reverse_cx = DMatrix::identity(4, 4);
    reverse_cx.swap_rows(1, 3);
    let mut swap = DMatrix::identity(4, 4);
    swap.swap_rows(1, 2);
    for op in circuit.steps.iter().flatten() {
        let a = op.qubits[0] as usize;
        match op.id {
            Gate::X => s.apply_one(a / 2, bit(a), &x),
            Gate::H => s.apply_one(a / 2, bit(a), &h),
            Gate::ZPow => {
                let [Param::Scalar(t)] = op.params.as_slice() else {
                    panic!("ZPow requires one exponent");
                };
                let mut phase = DMatrix::identity(2, 2);
                phase[(1, 1)] = C::from_polar(1.0, std::f64::consts::PI * f64::from(*t));
                s.apply_one(a / 2, bit(a), &phase);
            }
            Gate::CZPow => {
                let b = op.qubits[1] as usize;
                let (lo, hi) = (a.min(b), a.max(b));
                assert_ne!(lo, hi);
                let [Param::Scalar(t)] = op.params.as_slice() else {
                    panic!("CZPow requires one exponent");
                };
                let mut phase = DMatrix::identity(4, 4);
                phase[(3, 3)] = C::from_polar(1.0, std::f64::consts::PI * f64::from(*t));
                // Move the lower operand adjacent to the upper, apply the
                // symmetric phase and restore the original tensor order.
                for wire in lo..hi - 1 {
                    adjacent(&mut s, wire, &swap);
                }
                adjacent(&mut s, hi - 1, &phase);
                for wire in (lo..hi - 1).rev() {
                    adjacent(&mut s, wire, &swap);
                }
            }
            Gate::SWAP | Gate::CX | Gate::CZ => {
                let b = op.qubits[1] as usize;
                assert_eq!(a.abs_diff(b), 1);
                let same_site = a / 2 == b / 2;
                let reversed = if same_site { bit(a) == 1 } else { a > b };
                let matrix = match op.id {
                    Gate::SWAP => &swap,
                    Gate::CX if reversed => &reverse_cx,
                    Gate::CX => &cx,
                    _ => &cz,
                };
                adjacent(&mut s, a.min(b), matrix);
            }
            _ => panic!("gate outside depth-sweep fixture: {:?}", op.id),
        }
    }
    s
}

fn digit(site: usize, logical: usize) -> usize {
    if site % 2 == 0 {
        logical
    } else {
        ((logical & 1) << 1) | (logical >> 1)
    }
}

pub fn amplitude(s: &ColumnMps, n: usize, bits: u64) -> C {
    assert_eq!(2 * s.columns(), n);
    s.basis_amplitude((0..s.columns()).map(|i| digit(i, (bits >> (2 * i) & 3) as usize)))
}

pub fn shots(s: &ColumnMps, n: usize, count: usize, seed: u64) -> Vec<u64> {
    assert_eq!(2 * s.columns(), n);
    // The left environment sums all possibilities on wires below this site.
    // Contract the right suffix selected so far and evaluate its four possible
    // extensions against this environment. No dense statevector is formed.
    let sites = s.tensors();
    let mut envs = vec![DMatrix::identity(1, 1)];
    for t in sites.iter().take(sites.len() - 1) {
        let left = t.nrows() / 4;
        let last = envs.last().unwrap();
        let mut next = DMatrix::zeros(t.ncols(), t.ncols());
        for p in 0..4 {
            let slice = t.rows(p * left, left);
            next += slice.adjoint() * (last * slice);
        }
        envs.push(next);
    }
    let mut rng = StdRng::seed_from_u64(seed);
    (0..count)
        .map(|_| {
            let mut suffix = DVector::from_element(1, C::ONE);
            let mut address = 0u64;
            for (i, t) in sites.iter().enumerate().rev() {
                let left = t.nrows() / 4;
                let options: [_; 4] =
                    std::array::from_fn(|p| t.rows(digit(i, p) * left, left) * &suffix);
                let mass = options
                    .each_ref()
                    .map(|v| v.dotc(&(&envs[i] * v)).re.max(0.0));
                let high =
                    usize::from(rng.gen::<f64>() < (mass[2] + mass[3]) / mass.iter().sum::<f64>());
                let first = 2 * high;
                let low = usize::from(
                    rng.gen::<f64>() < mass[first + 1] / (mass[first] + mass[first + 1]),
                );
                let p = first + low;
                suffix = &options[p] / C::from(mass[p].sqrt());
                address |= (p as u64) << (2 * i);
            }
            address
        })
        .collect()
}

#[cfg(test)]
mod crossing_tests {
    use super::*;
    use quantsim_core::types::Operation;

    #[test]
    fn swaps_and_nonlocal_phases_preserve_wire_order_and_phase() {
        let mut c = Circuit::new(6);
        for q in [0, 1, 2, 4, 5] {
            c.steps.push(vec![Operation::new(Gate::H, vec![q], vec![])]);
        }
        for (gate, wires, params) in [
            (Gate::CZPow, vec![5, 0], vec![0.25]),
            (Gate::SWAP, vec![2, 3], vec![]),
            (Gate::SWAP, vec![2, 1], vec![]),
            (Gate::CZPow, vec![4, 0], vec![-0.5]),
            (Gate::CZPow, vec![2, 3], vec![0.25]),
        ] {
            c.steps.push(vec![Operation::new(gate, wires, params)]);
        }
        let mps = evolve(&c);
        let reference = c.run_grouped_prefix(c.steps.len()).unwrap();
        for bits in 0..64u64 {
            let difference = amplitude(&mps, 6, bits) - reference.amplitude(bits.into()).unwrap();
            assert!(difference.norm() < 1e-12, "basis {bits}: {difference}");
        }
    }
}
