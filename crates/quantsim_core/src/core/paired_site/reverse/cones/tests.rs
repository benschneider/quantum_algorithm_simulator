use super::ConePlan;
use crate::core::paired_site::{LocalPauliTerm, MpsReverseGate, MpsReversePlan, Pauli};
use nalgebra::{DMatrix, DVector};
use num_complex::Complex64 as C;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};

type Matrix = DMatrix<C>;

// Full-register matrix in logical wire order. The authored first operand
// is the high matrix bit even when its logical/physical wire label is smaller.
fn embed(n: usize, wires: &[usize], local: &Matrix) -> Matrix {
    let mask = wires.iter().fold(0, |bits, q| bits | (1usize << q));
    let digit = |address: usize| {
        wires
            .iter()
            .fold(0usize, |i, q| (i << 1) | ((address >> q) & 1))
    };
    Matrix::from_fn(1 << n, 1 << n, |out, input| {
        if (out ^ input) & !mask == 0 {
            local[(digit(out), digit(input))]
        } else {
            C::ZERO
        }
    })
}

fn pauli(p: Pauli) -> Matrix {
    let entries = match p {
        Pauli::X => [C::ZERO, C::ONE, C::ONE, C::ZERO],
        Pauli::Y => [C::ZERO, -C::I, C::I, C::ZERO],
        Pauli::Z => [C::ONE, C::ZERO, C::ZERO, -C::ONE],
    };
    Matrix::from_row_slice(2, 2, &entries)
}

fn dense_energy(
    n: usize,
    gates: &[MpsReverseGate],
    angles: &[f64],
    terms: &[(LocalPauliTerm, f64)],
) -> f64 {
    let mut ket = DVector::zeros(1 << n);
    ket[0] = C::ONE;
    let mut angles = angles.iter();
    for gate in gates {
        let matrix = match gate {
            MpsReverseGate::Ry(w) => {
                let (s, c) = (0.5 * angles.next().unwrap()).sin_cos();
                embed(
                    n,
                    &[*w],
                    &Matrix::from_row_slice(2, 2, &[c.into(), (-s).into(), s.into(), c.into()]),
                )
            }
            MpsReverseGate::One(w, m) => embed(n, &[*w], m),
            MpsReverseGate::Two(a, b, m) => embed(n, &[*a, *b], m),
            MpsReverseGate::Cz(a, b) => Matrix::from_diagonal(&DVector::from_fn(1 << n, |i, _| {
                if ((i >> a) & (i >> b) & 1) == 1 {
                    -C::ONE
                } else {
                    C::ONE
                }
            })),
        };
        ket = matrix * ket;
    }
    assert!(angles.next().is_none());
    terms
        .iter()
        .map(|&(term, weight)| {
            let op = match term {
                LocalPauliTerm::One(w, p) => embed(n, &[w], &pauli(p)),
                LocalPauliTerm::Two(a, p, b, q) => {
                    embed(n, &[a, b], &pauli(p).kronecker(&pauli(q)))
                }
            };
            weight * ket.dotc(&(op * &ket)).re
        })
        .sum()
}

fn fourier_with_phases() -> Matrix {
    Matrix::from_fn(4, 4, |i, j| {
        C::from_polar(
            0.5,
            FRAC_PI_2 * (i * j) as f64 + 0.21 * i as f64 - 0.48 * j as f64,
        )
    })
}

#[test]
fn permuted_complex_gates_and_local_paulis_match_full_register_shifts() {
    use LocalPauliTerm::{One, Two};
    use MpsReverseGate::{Cz, One as Gate, Ry, Two as Pair};
    use Pauli::{X, Y, Z};
    let layout = [[3, 1], [2, 0], [4, 5]];
    let h =
        Matrix::from_row_slice(2, 2, &[C::ONE, C::ONE, C::ONE, -C::ONE]) * C::from(FRAC_1_SQRT_2);
    let u = fourier_with_phases();
    let gates = [
        Ry(2),
        Ry(0),
        Gate(1, h),
        Pair(0, 2, u.clone()),
        Ry(4),
        Ry(1),
        Pair(0, 1, u.adjoint()),
        Ry(0),
        Cz(3, 2),
        Ry(2),
        Ry(3),
    ];
    let terms = [
        (One(2, Y), 0.57),
        (One(2, Y), -0.27),
        (Two(1, Y, 0, Y), -0.41),
        (Two(2, Y, 1, X), 0.32),
        (Two(3, Z, 0, X), 0.18),
        (One(3, X), 2.),
        (One(3, X), -2.),
    ];
    let params = [0.12, 0., -0.31, 0.6, 0., -0.75, 0.49];
    let (ops, weights): (Vec<_>, Vec<_>) = terms.iter().copied().unzip();
    let plan = MpsReversePlan::new(&layout, &gates, &ops, &weights, 0.125).unwrap();
    let physical = |w: usize| layout.iter().flatten().position(|&x| x == w).unwrap();
    let local_terms: Vec<_> = terms
        .iter()
        .map(|&(op, v)| {
            (
                match op {
                    One(w, p) => One(physical(w), p),
                    Two(a, p, b, q) => Two(physical(a), p, physical(b), q),
                },
                v,
            )
        })
        .collect();
    let cones = ConePlan::compile(6, &plan.steps, &local_terms).unwrap();
    let (energy, grad) = cones.evaluate(&plan.steps, &params, 0.125);
    let reference = |params: &[f64]| dense_energy(5, &gates, params, &terms);
    assert!((energy - (0.125 + reference(&params))).abs() < 1e-14);
    assert_eq!(grad.len(), params.len());
    assert_eq!(grad[2], 0.); // The rotation on wire 4 is disconnected.
    for (slot, actual) in grad.iter().enumerate() {
        let mut shifted = params;
        shifted[slot] += FRAC_PI_2;
        let plus = reference(&shifted);
        shifted[slot] = params[slot] - FRAC_PI_2;
        let expected = 0.5 * (plus - reference(&shifted));
        assert!(
            (actual - expected).abs() < 2e-14,
            "slot {slot}: {actual} vs {expected}"
        );
    }
}

fn zigzag_layout(n: usize) -> Vec<[usize; 2]> {
    (0..n / 2)
        .map(|i| {
            if i % 2 == 0 {
                [2 * i, 2 * i + 1]
            } else {
                [2 * i + 1, 2 * i]
            }
        })
        .collect()
}

#[test]
fn one_commuting_phase_layer_stays_local_and_keeps_the_zero_angle_derivative() {
    use MpsReverseGate::{Cz, Ry, Two};
    let n = 512;
    let q = 256;
    let phi = 0.87_f64;
    let mut cp = Matrix::identity(4, 4);
    cp[(3, 3)] = C::from_polar(1., phi);
    let mut gates = (0..n).map(Ry).collect::<Vec<_>>();
    gates.extend((0..n - 1).map(|a| {
        if a == q {
            Two(q + 1, q, cp.clone())
        } else {
            Cz(a, a + 1)
        }
    }));
    let layout = zigzag_layout(n);
    let physical = layout.iter().flatten().position(|&w| w == q).unwrap();
    let mut params: Vec<_> = (0..n).map(|i| 0.13 + (0.6 * i as f64).sin()).collect();
    params[q] = 0.;
    for (pauli, width) in [(Pauli::Z, 1), (Pauli::X, 3)] {
        let term = LocalPauliTerm::One(q, pauli);
        let plan = MpsReversePlan::new(&layout, &gates, &[term], &[1.], 0.).unwrap();
        let phys_term = LocalPauliTerm::One(physical, pauli);
        let cone = ConePlan::compile(n, &plan.steps, &[(phys_term, 1.)]).unwrap();
        assert_eq!(cone.max_width(), width);
        let (energy, gradient) = cone.evaluate(&plan.steps, &params, 0.);
        let (expected_energy, expected_grad) = match pauli {
            Pauli::Z => (1., 0.),
            _ => {
                let (s, c) = (params[q + 1] / 2.).sin_cos();
                (0., params[q - 1].cos() * (c * c + s * s * phi.cos()))
            }
        };
        assert!((energy - expected_energy).abs() < 1e-14);
        assert_eq!(gradient.len(), n);
        for (i, g) in gradient.into_iter().enumerate() {
            assert!((g - if i == q { expected_grad } else { 0. }).abs() < 1e-14);
        }
    }
}

#[test]
fn a_broad_cone_of_noncommuting_gates_declines_before_dense_allocation() {
    let n = 32;
    let layout = zigzag_layout(n);
    let u = fourier_with_phases();
    let gates: Vec<_> = (0..n - 1)
        .map(|q| MpsReverseGate::Two(q, q + 1, u.clone()))
        .collect();
    let term = LocalPauliTerm::One(n - 1, Pauli::X);
    let plan = MpsReversePlan::new(&layout, &gates, &[term], &[1.], 0.).unwrap();
    let wire = layout.iter().flatten().position(|&w| w == n - 1).unwrap();
    assert!(
        ConePlan::compile(n, &plan.steps, &[(LocalPauliTerm::One(wire, Pauli::X), 1.)]).is_none()
    );
}

#[test]
fn near_unitary_fixed_gates_remain_on_the_existing_fallback() {
    // Excluding a nominally unitary gate from a light cone drops its effect
    // on the norm if its columns are only orthogonal to the public tolerance.
    let mut scale = Matrix::identity(2, 2);
    scale[(1, 1)] += C::from(2e-13);
    let gates = [MpsReverseGate::Ry(1), MpsReverseGate::One(1, scale)];
    let term = LocalPauliTerm::One(0, Pauli::Z);
    let plan = MpsReversePlan::new(&[[0, 1]], &gates, &[term], &[1.], 0.).unwrap();
    assert!(ConePlan::compile(2, &plan.steps, &[(term, 1.)]).is_none());
}

#[test]
fn many_rotation_checkpoints_favor_one_plan_for_the_whole_observable() {
    use MpsReverseGate::{One, Ry, Two};
    let n = 128;
    let layout = zigzag_layout(n);
    let mut cx = Matrix::identity(4, 4);
    cx.swap_rows(2, 3);
    let h =
        Matrix::from_row_slice(2, 2, &[C::ONE, C::ONE, C::ONE, -C::ONE]) * C::from(FRAC_1_SQRT_2);
    let mut gates = Vec::new();
    for layer in 0..4 {
        for q in 0..n {
            gates.extend([One(q, h.clone()), Ry(q)]);
        }
        for q in (layer % 2..n - 1).step_by(2) {
            gates.push(Two(q, q + 1, cx.clone()));
        }
    }
    let terms: Vec<_> = (0..n)
        .map(|q| LocalPauliTerm::One(q, Pauli::Y))
        .chain(
            (0..n)
                .step_by(2)
                .map(|q| LocalPauliTerm::Two(q, Pauli::X, q + 1, Pauli::Y)),
        )
        .collect();
    let plan = MpsReversePlan::new(&layout, &gates, &terms, &vec![1.; terms.len()], 0.).unwrap();
    assert_eq!(
        plan.evaluation_method(&vec![0.3; 4 * n]),
        Ok("observable-cones")
    );
    let cones = plan.cones.get().unwrap().as_ref().unwrap();
    assert_eq!(cones.windows.len(), terms.len());
    assert!(cones.work() > 1024 * gates.len());
}

#[cfg(not(target_arch = "wasm32"))]
#[test]
fn parallel_cones_replay_all_energy_and_gradient_addends_in_order() {
    use rayon::ThreadPoolBuilder;

    // Cross multiple result batches, including an incomplete final batch.
    // Large cancelling terms and shared derivative slots expose regrouping.
    let layout = zigzag_layout(8);
    let gates: Vec<_> = (0..32).map(|i| MpsReverseGate::Ry(i % 8)).collect();
    let params: Vec<_> = (0..32).map(|i| (i as f64 + 0.5).sin()).collect();
    let terms: Vec<_> = (0..1539)
        .map(|i| {
            let a = i / 3 % 6;
            let term = LocalPauliTerm::Two(a, Pauli::X, a + 1, Pauli::Z);
            (term, [1e14, 0.137, -1e14][i % 3])
        })
        .collect();
    let (ops, weights): (Vec<_>, Vec<_>) = terms.iter().copied().unzip();
    let plan = MpsReversePlan::new(&layout, &gates, &ops, &weights, 0.123).unwrap();
    let cones = ConePlan::compile(8, &plan.steps, &terms).unwrap();
    assert!(cones.work() >= 32 * 1024);
    let run = |workers| {
        ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()
            .unwrap()
            .install(|| {
                let (e, g) = cones.evaluate(&plan.steps, &params, 0.123);
                (
                    e.to_bits(),
                    g.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                )
            })
    };
    let serial = run(1);
    assert_eq!(serial.1.len(), params.len());
    assert!(serial.1.iter().any(|&bits| f64::from_bits(bits).abs() > 1.));
    for workers in [2, 4, 8] {
        assert_eq!(run(workers), serial, "{workers} workers");
    }
}

#[test]
fn basis_exchanges_keep_both_wire_orders_and_all_derivatives() {
    let layout = [[0, 1], [2, 3]];
    let params = [0.13, -0.71, 1.38, 0.46];
    for a in 0..4 {
        for b in a + 1..4 {
            let mut swap = Matrix::identity(4, 4);
            swap.swap_rows(a, b);
            assert_eq!(super::basis_exchange(&swap), Some((a, b)));
            for (first, second) in [(0, 2), (2, 0)] {
                let mut gates: Vec<_> = (0..4).map(MpsReverseGate::Ry).collect();
                gates.push(MpsReverseGate::Two(first, second, swap.clone()));
                let terms = [LocalPauliTerm::Two(0, Pauli::X, 2, Pauli::Z)];
                let plan = MpsReversePlan::new(&layout, &gates, &terms, &[1.], 0.37).unwrap();
                let cone = ConePlan::compile(4, &plan.steps, &plan.cone_terms).unwrap();
                let (e, g) = cone.evaluate(&plan.steps, &params, 0.37);
                let (expected, grad) = plan.evaluate_canonical(&params).unwrap();
                assert!((e - expected).abs() < 2e-14);
                assert!(g.iter().zip(grad).all(|(x, y)| (x - y).abs() < 2e-14));
            }
            swap[(a, b)] = C::from_polar(1., 1e-15);
            assert_eq!(super::basis_exchange(&swap), None);
        }
    }
}
