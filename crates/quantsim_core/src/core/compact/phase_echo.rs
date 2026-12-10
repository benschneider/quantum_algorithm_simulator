//! U† D U on a basis input. A diagonal on k wires has a Walsh expansion
//! in 2^k products of Z. Clifford conjugation turns each Z into a Pauli,
//! so each product reaches a single basis address with a known phase.
mod factored;

#[cfg(test)]
use super::{AmplitudeBatch, AmplitudeBatchMethod};
use super::{Circuit, Gate, Operation, Param};
use crate::core::pauli_response::{pull_back_z, Gate as Clifford};
use crate::core::{stabilizer::gate_diagonal, types::QubitPrep, walsh};
use crate::{BasisIndex, ScaledAmplitude};
use num_complex::Complex64;
use std::collections::HashMap;

// Bound both the Walsh table and the total work of applying the diagonal and
// accumulating its transformed terms on wide basis addresses.
const MAX_TABLE_WIRES: usize = 12;
const MAX_PHASE_WIRES: usize = 256;
type Generator = (BasisIndex, BasisIndex, usize);

struct Phase {
    // Generator IDs in gate operand order. A fixed operand is folded into the lookup offset.
    wires: [Option<usize>; 3],
    fixed: usize,
    diagonal: [Complex64; 8],
}
const MAX_PHASE_OPERATIONS: usize = 1 << 14;
const MAX_TERM_WORK: usize = 1 << 21;

fn clifford(op: &Operation, inverse: bool) -> Option<Clifford> {
    if op.matrix.is_some() {
        return None;
    }
    Some(match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
        (Gate::H, &[a], []) => Clifford::H(a as usize),
        (Gate::X, &[a], []) => Clifford::X(a as usize),
        (Gate::Y, &[a], []) => Clifford::Y(a as usize),
        (Gate::Z, &[a], []) => Clifford::Z(a as usize),
        (Gate::CX, &[a, b], []) => Clifford::Cx(a as usize, b as usize),
        (Gate::CZ, &[a, b], []) => Clifford::Cz(a.min(b) as usize, a.max(b) as usize),
        (Gate::SWAP, &[a, b], []) => Clifford::Swap(a.min(b) as usize, a.max(b) as usize),
        (Gate::SqrtZ, &[a], []) | (Gate::ZPow, &[a], [Param::Scalar(0.5)]) => {
            if inverse {
                Clifford::Sdg(a as usize)
            } else {
                Clifford::S(a as usize)
            }
        }
        (Gate::ZPow, &[a], [Param::Scalar(-0.5)]) => {
            if inverse {
                Clifford::S(a as usize)
            } else {
                Clifford::Sdg(a as usize)
            }
        }
        _ => return None,
    })
}

fn inverse_columns(left: &[Operation], right: &[Operation]) -> bool {
    let matches = |(a, b): (&Operation, &Operation)| {
        clifford(a, false).is_some_and(|c| Some(c) == clifford(b, true))
    };
    if left.len() != right.len() {
        return false;
    }
    if left.iter().zip(right).all(matches) {
        return true;
    }
    let Some(first) = left.first().and_then(|op| clifford(op, false)) else {
        return false;
    };
    if !right
        .iter()
        .any(|op| clifford(op, true).as_ref() == Some(&first))
    {
        return false;
    }
    // The compact validator verifies disjoint operands within each editor column.
    let mut a: Vec<_> = left.iter().collect();
    let mut b: Vec<_> = right.iter().collect();
    a.sort_unstable_by_key(|op| op.qubits.iter().min());
    b.sort_unstable_by_key(|op| op.qubits.iter().min());
    a.into_iter().zip(b).all(matches)
}

pub(super) struct PhaseEchoPlan(Representation);

enum Representation {
    Support(HashMap<BasisIndex, Complex64>),
    Factored(Box<factored::Plan>),
}

impl PhaseEchoPlan {
    pub(super) fn compile(
        circuit: &Circuit,
        depth: usize,
        expected_queries: usize,
    ) -> Option<Self> {
        let expected_queries = expected_queries.max(1);
        let steps = &circuit.steps[..depth.min(circuit.steps.len())];
        if steps.len() < 3 || circuit.num_qubits > 65536 {
            return None;
        }
        let mut layers = 0;
        let mut clifford_count = 0usize;
        while layers + 1 < steps.len() - layers {
            let column = &steps[layers];
            if column.len() > (1 << 20) - clifford_count {
                return None;
            }
            if !inverse_columns(column, &steps[steps.len() - layers - 1]) {
                break;
            }
            layers += 1;
            clifford_count += column.len();
        }
        let middle = &steps[layers..steps.len() - layers];
        if clifford_count == 0 {
            return None;
        }

        let mut wire_ids = HashMap::new();
        let mut wires = Vec::new();
        let mut phases = Vec::new();
        for op in middle.iter().flatten() {
            if op.matrix.is_some() || phases.len() >= MAX_PHASE_OPERATIONS {
                return None;
            }
            let mut phase = Phase {
                diagonal: gate_diagonal(op)?,
                wires: [None; 3],
                fixed: 0,
            };
            for (slot, &q) in phase.wires.iter_mut().zip(&op.qubits) {
                let id = *wire_ids.entry(q).or_insert_with(|| {
                    wires.push(q as usize);
                    wires.len() - 1
                });
                if wires.len() > MAX_PHASE_WIRES {
                    return None;
                }
                *slot = Some(id);
            }
            phases.push(phase);
        }
        if wires.is_empty() {
            return None;
        }
        let small = wires.len() <= MAX_TABLE_WIRES
            && (1 << wires.len()) * (phases.len() + circuit.num_qubits.div_ceil(64))
                <= MAX_TERM_WORK;
        let remaining_workspace = if small {
            0
        } else {
            factored::remaining_workspace(
                circuit.num_qubits,
                wires.len(),
                clifford_count,
                phases.capacity(),
                expected_queries,
            )?
        };
        circuit.validate_compact_input("Clifford phase echo").ok()?;
        let mut word = BasisIndex::ZERO;
        for (q, prep) in circuit.initial_preps.iter().enumerate() {
            match prep {
                None | Some(QubitPrep::Zero) => {}
                Some(QubitPrep::One) => word.set_bit(q as u64, true),
                _ => return None,
            }
        }
        circuit
            .visit_compact_operations(steps.len(), "Clifford phase echo", |_| Ok(()))
            .ok()?;
        let mut gates = Vec::with_capacity(clifford_count);
        for op in steps[..layers].iter().flatten() {
            gates.push(clifford(op, false)?);
        }
        let generators = pull_back_z(circuit.num_qubits, &gates, &wires)?;
        if !small {
            let plan = factored::Plan::compile(
                word,
                generators,
                phases,
                expected_queries,
                circuit.num_qubits,
                remaining_workspace,
            )?;
            return Some(Self(Representation::Factored(Box::new(plan))));
        }
        let count = 1usize << wires.len();
        let coefficients = walsh_table(wires.len(), phases.iter(), |wire| wire);
        // Hash at most 2^k distinct endpoints even for very large query batches.
        let mut values = HashMap::new();
        let turns = [Complex64::ONE, Complex64::I, -Complex64::ONE, -Complex64::I];
        let mut phase = 0;
        for s in 0..count {
            // Consecutive Gray masks differ by one commuting involution.
            if s != 0 {
                let (x, z, p) = &generators[s.trailing_zeros() as usize];
                let sign = (&word & z).count_ones() & 1;
                phase = (phase + p + 2 * sign as usize) & 3;
                word ^= x;
            }
            *values.entry(word.clone()).or_insert(Complex64::ZERO) +=
                turns[phase] * coefficients[s ^ (s >> 1)];
        }
        values.values_mut().for_each(|value| *value /= count as f64);
        Some(Self(Representation::Support(values)))
    }

    pub(super) fn amplitudes(&self, addresses: &[BasisIndex]) -> Vec<Complex64> {
        match &self.0 {
            Representation::Support(values) => addresses
                .iter()
                .map(|a| values.get(a).copied().unwrap_or_default())
                .collect(),
            Representation::Factored(plan) => plan.amplitudes(addresses),
        }
    }

    pub(super) fn amplitude(&self, address: &BasisIndex) -> Complex64 {
        match &self.0 {
            Representation::Support(values) => values.get(address).copied().unwrap_or_default(),
            Representation::Factored(plan) => plan.amplitude(address),
        }
    }

    pub(super) fn scaled_amplitude(&self, address: &BasisIndex) -> ScaledAmplitude {
        match &self.0 {
            Representation::Support(values) => {
                ScaledAmplitude::from_complex(values.get(address).copied().unwrap_or_default())
            }
            Representation::Factored(plan) => plan.scaled_amplitude(address),
        }
    }
}

#[cfg(test)]
fn try_batch(circuit: &Circuit, depth: usize, addresses: &[BasisIndex]) -> Option<AmplitudeBatch> {
    let plan = PhaseEchoPlan::compile(circuit, depth, addresses.len())?;
    Some(AmplitudeBatch::new(
        AmplitudeBatchMethod::CliffordPhaseEcho,
        plan.amplitudes(addresses),
    ))
}

/// Unnormalized coefficients in binary order over the component's local wires.
fn walsh_table<'a>(
    width: usize,
    phases: impl Iterator<Item = &'a Phase>,
    local_bit: impl Fn(usize) -> usize,
) -> Vec<Complex64> {
    let mut coefficients = vec![Complex64::ONE; 1usize << width];
    for phase in phases {
        let [a, b, c] = phase
            .wires
            .map(|wire| wire.map_or(0, |q| 1usize << local_bit(q)));
        for (word, value) in coefficients.iter_mut().enumerate() {
            let local = phase.fixed
                | usize::from(word & a != 0)
                | (usize::from(word & b != 0) << 1)
                | (usize::from(word & c != 0) << 2);
            *value *= phase.diagonal[local];
        }
    }
    walsh::transform(&mut coefficients, |a, b| {
        let old_a = *a;
        *a += *b;
        *b = old_a - *b;
    });
    coefficients
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};

    fn op(gate: Gate, wires: &[u32], params: &[f32]) -> Operation {
        Operation::new(gate, wires.to_vec(), params.to_vec())
    }

    #[test]
    fn mixed_diagonals_and_signed_paulis_match_dense_in_physical_phase() {
        let mut rng = StdRng::seed_from_u64(911);
        for seed in 0..12 {
            let mut c = Circuit::new(6);
            let mut inverse = vec![];
            for _ in 0..8 {
                let mut wires = [0, 1, 2, 3, 4, 5];
                wires.shuffle(&mut rng);
                let [a, b, c0, d, e, f] = wires;
                let mut column = vec![
                    op(Gate::CX, &[a, b], &[]),
                    op(if rng.gen() { Gate::CZ } else { Gate::SWAP }, &[c0, d], &[]),
                    op(if rng.gen() { Gate::H } else { Gate::Y }, &[e], &[]),
                    op(Gate::ZPow, &[f], &[0.5]),
                ];
                c.steps.push(column.clone());
                column[3].params[0] = Param::Scalar(-0.5);
                column.shuffle(&mut rng);
                inverse.push(column);
            }
            c.steps.push(vec![
                op(Gate::CCZPow, &[3, 2, 1], &[-0.27]),
                op(Gate::Rz, &[5], &[0.62]),
            ]);
            c.steps.push(vec![
                op(Gate::CRz, &[2, 1], &[0.79]),
                op(Gate::FSim, &[3, 0], &[0., 0.29]),
            ]);
            c.steps.extend(inverse.into_iter().rev());
            c.initial_preps[seed % 6] = Some(QubitPrep::One);
            let mut addrs: Vec<_> = (0u32..64).map(BasisIndex::from).collect();
            addrs.extend_from_within(0..7);
            addrs.shuffle(&mut rng);
            let exact = c.run(&Default::default()).final_state_vector.unwrap();
            let batch = c.amplitudes_prefix(c.steps.len(), &addrs).unwrap();
            assert_eq!(batch.method(), AmplitudeBatchMethod::CliffordPhaseEcho);
            for (addr, actual) in addrs.iter().zip(batch.amplitudes()) {
                let amp = exact[usize::try_from(addr).unwrap()];
                let reference = Complex64::new(amp.re.into(), amp.im.into());
                assert!(
                    (*actual - reference).norm() < 2e-6,
                    "seed {seed} address {addr}: {actual} != {reference}"
                );
            }
        }
    }

    #[test]
    fn wide_basis_phases_and_duplicate_addresses() {
        let mut c = Circuit::new(180);
        c.initial_preps[169] = Some(QubitPrep::One);
        let p = 0.75;
        let h = op(Gate::H, &[176], &[]);
        let cx = op(Gate::CX, &[176, 179], &[]);
        c.steps = vec![
            vec![h.clone()],
            vec![cx.clone()],
            vec![op(Gate::CZPow, &[176, 179], &[p])],
            vec![cx],
            vec![h],
        ];
        let base = BasisIndex::from(1u8) << 169usize;
        let flipped = &base | (BasisIndex::from(1u8) << 176usize);
        let addrs = [base.clone(), BasisIndex::ZERO, flipped, base];
        let batch = try_batch(&c, 5, &addrs).unwrap();
        let unit = Complex64::from_polar(1., f64::from(p) * std::f64::consts::PI);
        for (a, b) in batch.amplitudes().iter().zip([
            (1. + unit) * 0.5,
            Complex64::ZERO,
            (1. - unit) * 0.5,
            (1. + unit) * 0.5,
        ]) {
            assert!((a - b).norm() < 1e-14);
        }
        let public = c.amplitudes_prefix(5, &addrs).unwrap();
        for (a, b) in batch.amplitudes().iter().zip(public.amplitudes()) {
            assert!((a - b).norm() < 1e-6, "{:?} {a} {b}", public.method());
        }
    }

    #[test]
    fn dependent_flips_fixed_operands_and_overlapping_factors_match_dense() {
        let mut c = Circuit::new(15);
        // q11 has a fixed conjugated Z. Zs on q12..14 have the same flip masks
        // as q0..2, with different signs on this nonzero input.
        for q in [1, 4, 11, 12, 14] {
            c.initial_preps[q] = Some(QubitPrep::One);
        }
        let cx: Vec<_> = (0..3).map(|q| op(Gate::CX, &[q, 12 + q], &[])).collect();
        let h: Vec<_> = (0..11).map(|q| op(Gate::H, &[q], &[])).collect();
        let s = vec![op(Gate::ZPow, &[2], &[0.5]), op(Gate::Y, &[3], &[])];
        c.steps = vec![
            s,
            h.clone(),
            cx.clone(),
            (0..15)
                .map(|q| op(Gate::ZPow, &[q], &[0.2 + q as f32 * 0.02]))
                .collect(),
            vec![
                op(Gate::CZPow, &[3, 4], &[0.21]),
                op(Gate::CCZPow, &[12, 11, 13], &[-0.37]),
            ],
            vec![
                op(Gate::CZPow, &[4, 5], &[-0.33]),
                op(Gate::Rz, &[11], &[0.47]),
            ],
            cx,
            h,
            vec![op(Gate::ZPow, &[2], &[-0.5]), op(Gate::Y, &[3], &[])],
        ];
        let high = (1u32 << 11) | (1 << 12) | (1 << 14);
        let mut keys: Vec<_> = (0u32..(1 << 11))
            .map(|low| BasisIndex::from(high | low))
            .collect();
        keys.extend([BasisIndex::ZERO, BasisIndex::from(high)]);
        let batch = c.amplitudes_prefix(c.steps.len(), &keys).unwrap();
        assert_eq!(batch.method(), AmplitudeBatchMethod::CliffordPhaseEcho);
        let dense = c.run(&Default::default()).final_state_vector.unwrap();
        for (key, value) in keys.iter().zip(batch.amplitudes()) {
            let expected = dense[usize::try_from(key).unwrap()];
            assert!(
                (value - Complex64::new(expected.re.into(), expected.im.into())).norm() < 2e-6,
                "{key}"
            );
        }
        assert!(
            (batch.amplitudes()[..1 << 11]
                .iter()
                .map(|v| v.norm_sqr())
                .sum::<f64>()
                - 1.)
                .abs()
                < 1e-12
        );
    }

    #[test]
    fn many_independent_generators_match_product_at_high_addresses() {
        let mut c = Circuit::new(256);
        let h: Vec<_> = (0..256).map(|q| op(Gate::H, &[q], &[])).collect();
        c.steps = vec![
            h.clone(),
            (0..256).map(|q| op(Gate::ZPow, &[q], &[0.5])).collect(),
            h,
        ];
        let keys = [
            BasisIndex::ZERO,
            BasisIndex::from(1u8) << 255,
            (BasisIndex::from(1u8) << 256) - 1u32,
        ];
        let batch = try_batch(&c, 3, &keys).unwrap();
        let even = Complex64::new(0.5, 0.5);
        let odd = even.conj();
        for (key, value) in keys.iter().zip(batch.amplitudes()) {
            let count = key.count_ones() as u32;
            let expected = even.powu(256 - count) * odd.powu(count);
            assert!((value - expected).norm() < expected.norm() * 1e-13);
        }
    }

    #[test]
    fn independent_kernel_signs_factor_and_a_connected_bridge_obeys_the_budget() {
        let mut c = Circuit::new(26);
        let hs: Vec<_> = (0..13).map(|q| op(Gate::H, &[q], &[])).collect();
        let copy: Vec<_> = (0..13).map(|q| op(Gate::CX, &[q, q + 13], &[])).collect();
        c.steps = vec![
            hs.clone(),
            copy.clone(),
            (0..26).map(|q| op(Gate::Rz, &[q], &[0.37])).collect(),
            copy,
            hs,
        ];
        // Each copied bit gives one independent kernel choice. The rotations on
        // its two copies add to one effective Rx(2θ) on its original wire.
        let keys = [
            BasisIndex::ZERO,
            5u32.into(),
            ((1u32 << 13) - 1).into(),
            (1u32 << 13).into(),
        ];
        let batch = try_batch(&c, 5, &keys).unwrap();
        let theta = f64::from(0.37f32);
        for (key, value) in keys[..3].iter().zip(batch.amplitudes()) {
            let bits = key.count_ones() as u32;
            let reference =
                Complex64::new(0., -theta.sin()).powu(bits) * theta.cos().powi(13 - bits as i32);
            assert!((value - reference).norm() < 2e-14);
        }
        assert_eq!(batch.amplitudes()[3], Complex64::ZERO);

        // These phase pairs are physically disjoint. Each connects two successive
        // free coordinates via opposite copies, so twelve bridges join 13 choices.
        c.steps.insert(
            3,
            (0..12)
                .map(|q| op(Gate::CZPow, &[q + 13, q + 1], &[0.27]))
                .collect(),
        );
        assert!(try_batch(&c, 6, &keys).is_some());
        c.steps[3].pop();
        assert!(try_batch(&c, 6, &keys).is_some());
        let many: Vec<_> = vec![BasisIndex::ZERO; 1 << 18];
        assert!(try_batch(&c, 6, &many).is_none());
    }

    #[test]
    fn cyclic_and_branched_kernel_sums_match_dense() {
        for tree in [false, true] {
            let mut c = Circuit::new(14);
            c.initial_preps[7] = Some(QubitPrep::One);
            c.initial_preps[9] = Some(QubitPrep::One);
            let before = vec![op(Gate::SqrtZ, &[2], &[]), op(Gate::Y, &[4], &[])];
            let hs: Vec<_> = (0..7).map(|q| op(Gate::H, &[q], &[])).collect();
            let copies: Vec<_> = (0..7).map(|q| op(Gate::CX, &[q, 7 + q], &[])).collect();
            c.steps = vec![
                before,
                hs.clone(),
                copies.clone(),
                (0..14)
                    .map(|q| op(Gate::Rz, &[q], &[0.3 * q as f32]))
                    .collect(),
            ];
            for q in 1..7 {
                let parent = if tree { (q - 1) / 2 } else { q - 1 };
                c.steps
                    .push(vec![op(Gate::CZPow, &[7 + q, parent], &[0.28])]);
            }
            if !tree {
                c.steps.push(vec![op(Gate::CZPow, &[7, 6], &[-0.43])]);
            }
            c.steps.extend([
                copies,
                hs,
                vec![op(Gate::ZPow, &[2], &[-0.5]), op(Gate::Y, &[4], &[])],
            ]);
            let high = (1u32 << 7) | (1u32 << 9);
            let mut keys: Vec<_> = (0..128).map(|low| BasisIndex::from(high | low)).collect();
            keys.push(BasisIndex::ZERO);
            let exact = c.run(&Default::default()).final_state_vector.unwrap();
            let b = try_batch(&c, c.steps.len(), &keys).unwrap();
            for (key, z) in keys.iter().zip(b.amplitudes()) {
                let e = exact[usize::try_from(key).unwrap()];
                assert!(
                    (z - Complex64::new(e.re.into(), e.im.into())).norm() < 2e-6,
                    "tree {tree}, index {key}"
                );
            }
        }
    }

    #[test]
    fn pairwise_kernel_clique_declines_at_the_intermediate_width_limit() {
        // One pivot for each edge of K13. Each vertex receives the XOR of its
        // incident edges. Every physical phase is local, and every pivot factor
        // depends on exactly two kernel variables, but the first bucket needs 13.
        let mut c = Circuit::new(78 + 13);
        let mut compute = vec![(0..78).map(|q| op(Gate::H, &[q], &[])).collect()];
        let mut edge = 0;
        for v in 0..13 {
            for w in 0..v {
                compute.push(vec![op(Gate::CX, &[edge, 78 + v], &[])]);
                compute.push(vec![op(Gate::CX, &[edge, 78 + w], &[])]);
                edge += 1;
            }
        }
        c.steps = compute.clone();
        c.steps
            .push((0..91).map(|q| op(Gate::ZPow, &[q], &[0.31])).collect());
        c.steps.extend(compute.into_iter().rev());
        assert!(try_batch(&c, c.steps.len(), &[BasisIndex::ZERO]).is_none());
    }

    #[test]
    fn prepared_scaled_products_and_kernel_sums_survive_underflow() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<PhaseEchoPlan>();
        for copies in [false, true] {
            let n = 256;
            let active = if copies { n / 2 } else { n };
            let mut c = Circuit::new(n);
            let h: Vec<_> = (0..active as u32).map(|q| op(Gate::H, &[q], &[])).collect();
            let mut prefix = vec![h];
            if copies {
                prefix.push(
                    (0..active as u32)
                        .map(|q| op(Gate::CX, &[q, q + active as u32], &[]))
                        .collect(),
                );
            }
            c.steps = prefix.clone();
            let theta = 0.001f32;
            c.steps.push(
                (0..n as u32)
                    .map(|q| op(Gate::Rz, &[q], &[theta]))
                    .collect(),
            );
            c.steps.extend(prefix.into_iter().rev());
            let plan = PhaseEchoPlan::compile(&c, c.steps.len(), 1).unwrap();
            let key = (BasisIndex::from(1u8) << active) - 1u32;
            let scaled = plan.scaled_amplitude(&key);
            let angle = f64::from(theta) * if copies { 1. } else { 0.5 };
            let expected = 2. * active as f64 * angle.sin().log2();
            assert!((scaled.log2_probability() - expected).abs() < 3e-10);
            // Both 128 and 256 powers of -i are positive real.
            assert!(scaled.mantissa().re > 0. && scaled.mantissa().im.abs() < 1e-12);
            assert_eq!(plan.amplitude(&key), Complex64::ZERO);
            let keys = [key.clone(), BasisIndex::ZERO, key];
            assert_eq!(
                plan.amplitudes(&keys),
                keys.iter().map(|q| plan.amplitude(q)).collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn mismatched_inverse_and_oversized_phase_decline() {
        let mut c = Circuit::new(15);
        let h = op(Gate::H, &[0], &[]);
        c.steps = vec![
            vec![h.clone()],
            vec![op(Gate::Rz, &[0], &[0.7])],
            vec![op(Gate::H, &[1], &[])],
        ];
        let keys = [BasisIndex::ZERO];
        assert!(try_batch(&c, 3, &keys).is_none());
        c.steps[2][0] = h;
        c.initial_preps[0] = Some(QubitPrep::Plus);
        assert!(try_batch(&c, 3, &keys).is_none());
        c.initial_preps[0] = None;
        c.steps[1].push(op(Gate::Z, &[0], &[]));
        assert!(try_batch(&c, 3, &keys).is_none());
        c.steps[0] = (0..15).map(|q| op(Gate::H, &[q], &[])).collect();
        c.steps[2] = c.steps[0].clone();
        c.steps[1] = (0..14)
            .step_by(2)
            .map(|q| op(Gate::CZPow, &[q, q + 1], &[0.22]))
            .collect();
        c.steps.insert(
            2,
            (1..14)
                .step_by(2)
                .map(|q| op(Gate::CZPow, &[q, q + 1], &[0.22]))
                .collect(),
        );
        assert!(try_batch(&c, 4, &keys).is_none());
    }
}
