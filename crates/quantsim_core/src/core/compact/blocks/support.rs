//! Surviving signed Pauli constraints on a computational-basis readout.
//! Generators span a subgroup of the state's stabilizers. Through a non-Clifford
//! gate we keep the subgroup that provably commutes with it. Products of
//! generators can survive even when neither generator survives individually.
use super::network;
use crate::{
    circuit::Circuit,
    types::{Gate, Param, QubitPrep},
};
use nalgebra::SMatrix;
use num_complex::Complex64;

#[derive(Clone, Copy)]
struct Row {
    x: u128,
    z: u128,
    // The operator is i^phase X^x Z^z (all Xs precede all Zs).
    phase: u8,
}

impl Row {
    fn multiply(&mut self, rhs: Self) {
        self.phase = (self.phase + rhs.phase + 2 * parity(self.z & rhs.x)) % 4;
        self.x ^= rhs.x;
        self.z ^= rhs.z;
    }
}

fn parity(bits: u128) -> u8 {
    (bits.count_ones() & 1) as u8
}

// Intersect the span with a single homogeneous binary constraint.
fn restrict(rows: &mut Vec<Row>, violates: impl Fn(&Row) -> bool) {
    if let Some(i) = rows.iter().position(&violates) {
        let pivot = rows.swap_remove(i);
        for row in rows.iter_mut().filter(|r| violates(r)) {
            row.multiply(pivot);
        }
    }
}

// Conjugation by exp(-i angle P / 2) for a one-wire Hermitian Pauli P.
// Exact half-integer power exponents specify multiples of a quarter turn.
// For other angles only the commuting part of the subgroup is retained.
fn rotate(rows: &mut Vec<Row>, x: u128, z: u128, quarter_turns: Option<u8>) {
    let anti = |r: &Row| ((r.x & z) ^ (r.z & x)) != 0;
    let Some(turns) = quarter_turns else {
        return restrict(rows, anti);
    };
    if turns == 0 {
        return;
    }
    for row in rows.iter_mut().filter(|r| anti(r)) {
        if turns == 2 {
            row.phase ^= 2;
        } else {
            // For one quarter turn Q -> -i P Q. For three, Q -> i P Q.
            row.phase = (row.phase + 4 - turns + parity(x & z) + 2 * parity(z & row.x)) % 4;
            row.x ^= x;
            row.z ^= z;
        }
    }
}

fn exact_turns(power: f32) -> Option<u8> {
    let turns = 2.0 * (f64::from(power) % 2.0);
    (turns.fract() == 0.).then(|| (turns as i8).rem_euclid(4) as u8)
}

// For U[r,c] != 0, an input Z parity must equal the transported output
// parity, up to a common sign. A mask therefore annihilates all differences
// between columns in a row. The resulting row signs must also be affine.
fn transport_z<const D: usize>(
    rows: &mut Vec<Row>,
    wires: &[u32],
    matrix: SMatrix<Complex64, D, D>,
) -> Option<()> {
    debug_assert!(matches!(D, 2 | 4) && D == 1 << wires.len());
    if matrix.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let physical = |local: usize| -> u128 {
        wires.iter().rev().enumerate().fold(0, |mask, (bit, &q)| {
            mask | ((((local >> bit) & 1) as u128) << q)
        })
    };
    let mut first = [0; D];
    let mut differences = [false; D];
    for r in 0..D {
        let pivot = (0..D).find(|&c| matrix[(r, c)] != Complex64::ZERO)?;
        first[r] = pivot;
        for c in pivot + 1..D {
            if matrix[(r, c)] != Complex64::ZERO {
                differences[c ^ pivot] = true;
            }
        }
    }
    if D == 4 {
        // f(00) ^ f(01) ^ f(10) ^ f(11) vanishes for an affine bit function.
        differences[first.iter().fold(0, |a, &b| a ^ b)] = true;
    }

    for &q in wires {
        restrict(rows, |r| r.x & (1 << q) != 0);
    }
    for (delta, &needed) in differences.iter().enumerate().skip(1) {
        if needed {
            let mask = physical(delta);
            restrict(rows, |r| parity(r.z & mask) != 0);
        }
    }
    let fixed = physical(first[0]);
    let input_masks: [_; D] = std::array::from_fn(|r| physical(first[r] ^ first[0]));
    let operands = physical(D - 1);
    for row in rows {
        let input = row.z;
        row.phase ^= 2 * parity(input & fixed);
        row.z &= !operands;
        for (bit, &q) in wires.iter().rev().enumerate() {
            row.z |= u128::from(parity(input & input_masks[1 << bit])) << q;
        }
    }
    Some(())
}

pub(super) fn checks(circuit: &Circuit, depth: usize) -> Vec<(u128, bool)> {
    let n = circuit.num_qubits;
    if !(1..=128).contains(&n) || circuit.initial_state.is_some() || depth > circuit.steps.len() {
        return Vec::new();
    }
    let mut rows: Vec<_> = (0..n)
        .map(|q| {
            let bit = 1 << q;
            let prep = circuit
                .initial_preps
                .get(q)
                .copied()
                .flatten()
                .unwrap_or(QubitPrep::Zero);
            let (x, z, phase) = match prep {
                QubitPrep::Zero => (0, bit, 0),
                QubitPrep::One => (0, bit, 2),
                QubitPrep::Plus => (bit, 0, 0),
                QubitPrep::Minus => (bit, 0, 2),
            };
            Row { x, z, phase }
        })
        .collect();
    for column in &circuit.steps[..depth] {
        let mut occupied = 0u128;
        for op in column {
            if rows.is_empty() || op.matrix.is_some() {
                return Vec::new();
            }
            for &q in &op.qubits {
                if q as usize >= n || occupied & (1u128 << q) != 0 {
                    return Vec::new();
                }
                occupied |= 1u128 << q;
            }
            if op.params.iter().any(|Param::Scalar(p)| !p.is_finite()) {
                return Vec::new();
            }
            match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
                (Gate::H, &[q], []) => {
                    let bit = 1 << q;
                    for r in &mut rows {
                        r.phase ^= 2 * parity(r.x & r.z & bit);
                        let swap = (r.x ^ r.z) & bit;
                        r.x ^= swap;
                        r.z ^= swap;
                    }
                }
                (Gate::CX, &[a, b], []) => {
                    for r in &mut rows {
                        r.x ^= ((r.x >> a) & 1) << b;
                        r.z ^= ((r.z >> b) & 1) << a;
                    }
                }
                (Gate::CZ, &[a, b], []) => {
                    for r in &mut rows {
                        let xa = (r.x >> a) & 1;
                        let xb = (r.x >> b) & 1;
                        r.phase ^= 2 * (xa & xb) as u8;
                        r.z ^= (xa << b) | (xb << a);
                    }
                }
                (Gate::SWAP, &[a, b], []) => {
                    for r in &mut rows {
                        for m in [&mut r.x, &mut r.z] {
                            let swap = ((*m >> a) ^ (*m >> b)) & 1;
                            *m ^= (swap << a) | (swap << b);
                        }
                    }
                }
                (
                    Gate::X | Gate::Y | Gate::Z | Gate::SqrtX | Gate::SqrtY | Gate::SqrtZ,
                    &[q],
                    [],
                )
                | (
                    Gate::Rx | Gate::Ry | Gate::Rz | Gate::XPow | Gate::YPow | Gate::ZPow,
                    &[q],
                    [_],
                ) => {
                    let bit = 1 << q;
                    let x = if matches!(op.id, Gate::Z | Gate::SqrtZ | Gate::Rz | Gate::ZPow) {
                        0
                    } else {
                        bit
                    };
                    let z = if matches!(op.id, Gate::X | Gate::SqrtX | Gate::Rx | Gate::XPow) {
                        0
                    } else {
                        bit
                    };
                    let turns = match (&op.id, op.params.as_slice()) {
                        (Gate::X | Gate::Y | Gate::Z, _) => Some(2),
                        (Gate::SqrtX | Gate::SqrtY | Gate::SqrtZ, _) => Some(1),
                        (Gate::XPow | Gate::YPow | Gate::ZPow, [Param::Scalar(p)]) => {
                            exact_turns(*p)
                        }
                        _ => None,
                    };
                    rotate(&mut rows, x, z, turns);
                }
                (_, [_], _) => {
                    if network::one_wire(circuit, op)
                        .and_then(|m| transport_z(&mut rows, &op.qubits, m))
                        .is_none()
                    {
                        return Vec::new();
                    }
                }
                (_, [_, _], _) => {
                    if network::two_wire(circuit, op)
                        .and_then(|m| transport_z(&mut rows, &op.qubits, m))
                        .is_none()
                    {
                        return Vec::new();
                    }
                }
                _ => return Vec::new(),
            }
        }
    }
    // The diagonal subgroup can contain products of nondiagonal rows.
    let mut xs = rows.iter().fold(0, |m, r| m | r.x);
    while xs != 0 {
        let bit = xs & xs.wrapping_neg();
        restrict(&mut rows, |r| r.x & bit != 0);
        xs ^= bit;
    }
    rows.into_iter()
        .map(|r| {
            debug_assert_eq!(r.phase & 1, 0);
            (r.z, r.phase == 2)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        circuit::RunOptions,
        types::{GateMatrix, Operation},
    };
    use rand::{rngs::StdRng, Rng, SeedableRng};

    fn push(c: &mut Circuit, gate: Gate, wires: &[u32], params: &[f32]) {
        c.steps
            .push(vec![Operation::new(gate, wires.to_vec(), params.to_vec())]);
    }

    fn compare_dense(c: &Circuit, depth: usize) -> usize {
        let constraints = checks(c, depth);
        let dense = c.run_prefix(depth, &RunOptions::default());
        assert!(dense.diagnostics.is_empty(), "{:?}", dense.diagnostics);
        let amplitudes = dense.final_state_vector.unwrap();
        let mut rejected = 0;
        for (word, amplitude) in amplitudes.iter().enumerate() {
            if constraints
                .iter()
                .any(|&(mask, sign)| (parity(mask & word as u128) != 0) != sign)
            {
                assert!(
                    amplitude.norm() < 3e-6,
                    "depth {depth}, word {word}: {amplitude:?}, {constraints:?}"
                );
                rejected += 1;
            }
        }
        rejected
    }

    #[test]
    fn signed_check_survives_arbitrary_pair_phase_and_breaks_on_local_phase() {
        let mut c = Circuit::new(4);
        // In |++++>, the four-X translation commutes with every pair phase.
        // A minus preparation changes its eigenvalue to -1. The final H layer
        // converts this sign into an odd output parity across the register.
        c.initial_preps = vec![Some(QubitPrep::Plus); 4];
        c.initial_preps[2] = Some(QubitPrep::Minus);
        for (q, t, p) in [(3, 1, 0.137), (0, 3, -0.271), (2, 1, 0.513)] {
            push(&mut c, Gate::CX, &[q, t], &[]);
            push(&mut c, Gate::ZPow, &[t], &[p]);
            push(&mut c, Gate::CX, &[q, t], &[]);
        }
        for q in 0..4 {
            push(&mut c, Gate::H, &[q], &[]);
        }
        assert_eq!(checks(&c, c.steps.len()), [(15, true)]);
        assert_eq!(compare_dense(&c, c.steps.len()), 8);
        c.steps.insert(
            c.steps.len() - 4,
            vec![Operation::new(Gate::ZPow, vec![0], vec![0.273])],
        );
        assert!(checks(&c, c.steps.len()).is_empty());
    }

    #[test]
    fn inverted_control_preserves_odd_parity_after_exchange() {
        for (control, target) in [(0, 1), (1, 0)] {
            let mut c = Circuit::new(2);
            push(&mut c, Gate::H, &[control], &[]);
            push(&mut c, Gate::X, &[control], &[]);
            push(&mut c, Gate::CX, &[control, target], &[]);
            push(&mut c, Gate::X, &[control], &[]);
            push(&mut c, Gate::Rz, &[target], &[0.371]);
            push(&mut c, Gate::FSim, &[target, control], &[0.731, -0.213]);
            assert_eq!(checks(&c, c.steps.len()), [(3, true)]);
            assert_eq!(compare_dense(&c, c.steps.len()), 2);
            push(&mut c, Gate::Ry, &[target], &[0.61]);
            assert!(checks(&c, c.steps.len()).is_empty());
            let dense = c.run_prefix(c.steps.len(), &RunOptions::default());
            assert!(dense
                .final_state_vector
                .unwrap()
                .iter()
                .all(|z| z.norm() > 0.01));
        }
    }

    #[test]
    fn nearly_clifford_power_cannot_certify_a_tiny_nonzero_amplitude() {
        let mut c = Circuit::new(1);
        push(&mut c, Gate::H, &[0], &[]);
        push(&mut c, Gate::ZPow, &[0], &[1.0]);
        push(&mut c, Gate::H, &[0], &[]);
        assert_eq!(checks(&c, 3), [(1, true)]);
        for bits in [1f32.to_bits() - 1, 1f32.to_bits() + 1] {
            let p = f32::from_bits(bits);
            c.steps[1][0].params[0] = Param::Scalar(p);
            assert!(checks(&c, 3).is_empty());
            // The zero-output amplitude is (1 + exp(i*pi*p))/2. It is
            // smaller than the random dense test tolerance but is observable.
            let magnitude = (f64::from(p) * std::f64::consts::FRAC_PI_2).cos().abs();
            assert!(magnitude > 1e-8 && magnitude < 2e-7);
        }
    }

    #[test]
    fn exchange_preserves_signed_pair_parity_above_word_boundary() {
        let mut c = Circuit::new(128);
        c.initial_preps[127] = Some(QubitPrep::One);
        push(&mut c, Gate::FSim, &[127, 2], &[0.879, 0.341]);
        let masks = checks(&c, 1);
        assert_eq!(masks.len(), 127);
        assert!(masks.contains(&((1 << 127) | 4, true)));
    }

    #[test]
    fn seeded_prefixes_agree_with_dense_evolution() {
        use Gate::*;
        let mut rng = StdRng::seed_from_u64(534983);
        let mut rejected = 0;
        for _ in 0..72 {
            let mut c = Circuit::new(4);
            for p in &mut c.initial_preps {
                *p = Some(
                    [
                        QubitPrep::Zero,
                        QubitPrep::One,
                        QubitPrep::Plus,
                        QubitPrep::Minus,
                    ][rng.gen_range(0..4)],
                );
            }
            for _ in 0..14 {
                let a = rng.gen_range(0..4);
                let b = (a + rng.gen_range(1..4)) % 4;
                let angle = [0.137, -0.5, 1.5, -1.0, 0.0][rng.gen_range(0..5)];
                match rng.gen_range(0..26) {
                    i @ 0..=6 => push(
                        &mut c,
                        [X, Y, Z, SqrtX, SqrtY, SqrtZ, H][i].clone(),
                        &[a],
                        &[],
                    ),
                    i @ 7..=12 => push(
                        &mut c,
                        [Rx, Ry, Rz, XPow, YPow, ZPow][i - 7].clone(),
                        &[b],
                        &[angle],
                    ),
                    i @ 13..=17 => push(
                        &mut c,
                        [CX, CZ, SWAP, MOVE, SYC][i - 13].clone(),
                        &[a, b],
                        &[],
                    ),
                    18 => push(&mut c, FSim, &[a, b], &[angle, 0.46]),
                    19 => push(&mut c, PhasedXPow, &[a], &[0.23, angle]),
                    20 => push(&mut c, CRz, &[b, a], &[angle]),
                    21 => push(&mut c, CZPow, &[a, b], &[angle]),
                    22 => push(&mut c, CY, &[a, b], &[]),
                    23 => push(&mut c, CXPow, &[b, a], &[angle]),
                    24 => push(&mut c, CYPow, &[a, b], &[angle]),
                    _ => push(&mut c, H, &[b], &[]),
                };
                rejected += compare_dense(&c, c.steps.len());
            }
        }
        assert!(rejected > 1000);
    }

    #[test]
    fn transported_parities_exhaust_all_two_wire_matrix_supports() {
        // Track the original parity on spectator wires 2 and 3. Each remaining
        // generator then identifies both sides of U Z(in) = ±Z(out) U.
        for support in 1..=u16::MAX {
            if (0..4).any(|r| (support >> (4 * r)) & 15 == 0) {
                continue;
            }
            let present = |r: usize, c: usize| support & (1 << (4 * r + c)) != 0;
            let matrix = SMatrix::<Complex64, 4, 4>::from_fn(|r, c| {
                if present(r, c) {
                    Complex64::new(0.0, f64::from_bits(1))
                } else {
                    Complex64::ZERO
                }
            });
            let mut generators = vec![
                Row {
                    x: 0,
                    z: 5,
                    phase: 0,
                },
                Row {
                    x: 0,
                    z: 10,
                    phase: 0,
                },
            ];
            transport_z(&mut generators, &[1, 0], matrix).unwrap();
            let mut certified = [false; 32];
            for subset in 0..1 << generators.len() {
                let mut product = Row {
                    x: 0,
                    z: 0,
                    phase: 0,
                };
                for (i, &row) in generators.iter().enumerate() {
                    if subset & (1 << i) != 0 {
                        product.multiply(row);
                    }
                }
                certified[product.z as usize + 8 * product.phase as usize] = true;
            }
            for (index, &found) in certified.iter().enumerate() {
                let input_mask = (index >> 2) & 3;
                let output_mask = index & 3;
                let sign = (index >> 4) as u32;
                let exact = (0..4).all(|r| {
                    (0..4).all(|c| {
                        !present(r, c)
                            || ((c & input_mask) ^ (r & output_mask)).count_ones() & 1 == sign
                    })
                });
                assert_eq!(found, exact, "support {support:04x}, signed pair {index}");
            }
        }
    }

    #[test]
    fn overrides_and_malformed_gates_cannot_certify_outputs() {
        let mut c = Circuit::new(2);
        push(&mut c, Gate::X, &[0], &[]);
        c.steps[0][0].matrix = Some(Box::new(GateMatrix::BigEndian(
            nalgebra::DMatrix::identity(2, 2),
        )));
        assert!(checks(&c, 1).is_empty());
        c.steps[0][0].matrix = None;
        c.steps[0][0].id = Gate::Custom;
        assert!(checks(&c, 1).is_empty());
        c.steps[0][0] = Operation::new(Gate::Rz, vec![0], vec![f32::NAN]);
        assert!(checks(&c, 1).is_empty());
        c.steps[0][0] = Operation::new(Gate::CX, vec![1, 2], vec![]);
        assert!(checks(&c, 1).is_empty());
        c.initial_state = Some(vec![]);
        assert!(checks(&c, 0).is_empty());
    }
}
