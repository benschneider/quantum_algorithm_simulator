use super::Circuit;
use crate::core::types::{Gate, Operation, Param, QubitPrep};
use num_complex::{Complex32, Complex64};

/// A uniform-magnitude phase index in final wire coordinates for full editor readout.
#[derive(Debug)]
pub struct PhaseIndex {
    groups: Vec<PhaseGroup>,
    phases: [Complex32; 8],
    dimension: usize,
}

#[derive(Debug)]
struct PhaseGroup {
    // Each bit is one gate's parity. Each byte of the address contributes an XOR.
    tables: Vec<[u64; 256]>,
    // Bit planes of the gates' exponents in units of pi/4, modulo eight.
    weights: [u64; 3],
}

impl PhaseGroup {
    fn exponent(&self, parities: u64) -> usize {
        let [ones, twos, fours] = self.weights;
        if twos | fours == 0 {
            // Every used parity has unit weight in a T-only group.
            return parities.count_ones() as usize;
        }
        ((parities & ones).count_ones()
            + 2 * (parities & twos).count_ones()
            + 4 * (parities & fours).count_ones()) as usize
    }
}

pub(in crate::core) fn phase_weight(op: &Operation) -> Option<u8> {
    match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
        (Gate::ZPow, [_], [Param::Scalar(0.25)]) => Some(1),
        (Gate::SqrtZ, [_], []) | (Gate::ZPow, [_], [Param::Scalar(0.5)]) => Some(2),
        (Gate::Z, [_], []) | (Gate::ZPow, [_], [Param::Scalar(1.0)]) => Some(4),
        (Gate::ZPow, [_], [Param::Scalar(-0.25)]) => Some(7),
        _ => None,
    }
}

/// A sparse phase polynomial. Each linear weight is in units of π/4,
/// and each pair weight in units of π/2. A variable is a wire in the
/// wide backend and an XOR mask in the dense editor's final coordinates.
#[derive(Clone, Debug)]
pub(in crate::core) struct QuadraticPhase {
    linear: Vec<(u32, u8)>,
    pairs: Vec<(u32, u32, i8)>,
}

pub(in crate::core) fn controlled_quarters(op: &Operation) -> Option<i8> {
    match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
        (Gate::CZPow, [_, _], [Param::Scalar(0.5)]) => Some(1),
        (Gate::CZPow, [_, _], [Param::Scalar(-0.5)]) => Some(-1),
        _ => None,
    }
}

pub(in crate::core) fn unit_phase(exponent: u8) -> Complex64 {
    const H: f64 = std::f64::consts::FRAC_1_SQRT_2;
    let (re, im) = [
        (1., 0.),
        (H, H),
        (0., 1.),
        (-H, H),
        (-1., 0.),
        (-H, -H),
        (0., -1.),
        (H, -H),
    ][usize::from(exponent & 7)];
    Complex64::new(re, im)
}

fn merge_linear(terms: &mut Vec<(u32, u8)>) {
    terms.sort_unstable_by_key(|&(id, _)| id);
    terms.dedup_by(|(id, w), (previous, accumulated)| {
        if id != previous {
            return false;
        }
        *accumulated = accumulated.wrapping_add(*w) & 7;
        true
    });
    terms.retain(|&(_, w)| w & 7 != 0);
}

impl QuadraticPhase {
    pub(in crate::core) fn new(linear: Vec<u8>, pairs: Vec<(u32, u32, i8)>) -> Self {
        let linear = linear
            .into_iter()
            .enumerate()
            .filter(|&(_, w)| w & 7 != 0)
            .map(|(q, w)| (q as u32, w & 7))
            .collect();
        Self::from_terms(linear, pairs)
    }

    fn from_terms(mut linear: Vec<(u32, u8)>, mut pairs: Vec<(u32, u32, i8)>) -> Self {
        merge_linear(&mut linear);
        for (a, b, w) in &mut pairs {
            if *a > *b {
                std::mem::swap(a, b);
            }
            *w &= 3;
        }
        pairs.sort_unstable_by_key(|&(a, b, _)| (a, b));
        pairs.dedup_by(|(a, b, w), (prev_a, prev_b, acc)| {
            if a != prev_a || b != prev_b {
                return false;
            }
            *acc = (*acc + *w) & 3;
            true
        });
        pairs.retain(|&(_, _, w)| w != 0);
        Self { linear, pairs }
    }

    pub(in crate::core) fn linear(&self) -> &[(u32, u8)] {
        &self.linear
    }

    /// Common endpoint of every nonzero quadratic term, if one exists.
    pub(in crate::core) fn star_hub(&self) -> Option<u32> {
        let &(a, b, _) = self.pairs.first()?;
        [a, b]
            .into_iter()
            .find(|hub| self.pairs.iter().all(|(q, r, _)| q == hub || r == hub))
    }

    pub(in crate::core) fn pairs(&self) -> &[(u32, u32, i8)] {
        &self.pairs
    }

    pub(in crate::core) fn exponent(&self, bit: impl Fn(u32) -> bool) -> u8 {
        let mut value = 0u8;
        for &(q, weight) in &self.linear {
            if bit(q) {
                value = value.wrapping_add(weight);
            }
        }
        for &(a, b, weight) in &self.pairs {
            if bit(a) && bit(b) {
                value = value.wrapping_add(2 * weight as u8);
            }
        }
        value & 7
    }

    /// In the editor each variable denotes the parity of a packed mask.
    /// Two Boolean parities obey 2ab = a + b − (a XOR b).
    fn into_parity_masks(self) -> Vec<(u32, u8)> {
        let mut terms = self.linear;
        if !self.pairs.is_empty() {
            for (a, b, w) in self.pairs {
                let w = w as u8;
                terms.extend([(a, w), (b, w), (a ^ b, 8 - w)]);
            }
            merge_linear(&mut terms);
        }
        terms
    }
}

impl PhaseIndex {
    fn columns(c: &Circuit, step_count: usize) -> Option<std::ops::Range<usize>> {
        let n = c.num_qubits;
        let steps = &c.steps[..step_count.min(c.steps.len())];
        if !(1..=21).contains(&n)
            || c.initial_state.is_some()
            || c.initial_preps
                .iter()
                .flatten()
                .any(|p| !matches!(p, QubitPrep::Zero))
        {
            return None;
        }
        let mut prepared = 0u32;
        let mut start = 0;
        while prepared.count_ones() < n as u32 {
            for op in steps.get(start)? {
                let &[q] = op.qubits.as_slice() else {
                    return None;
                };
                if op.id != Gate::H
                    || !op.params.is_empty()
                    || op.matrix.is_some()
                    || q as usize >= n
                    || prepared & (1 << q) != 0
                {
                    return None;
                }
                prepared |= 1 << q;
            }
            start += 1;
        }
        let mut end = start;
        for column in &steps[start..] {
            let mut used = 0u32;
            let eligible = column.iter().all(|op| {
                if op.matrix.is_some() {
                    return false;
                }
                if !matches!(
                    (&op.id, op.qubits.as_slice(), op.params.as_slice()),
                    (Gate::CX, [_, _], [])
                ) && phase_weight(op).is_none()
                    && controlled_quarters(op).is_none()
                {
                    return false;
                }
                op.qubits.iter().all(|&q| {
                    if q as usize >= n || used & (1 << q) != 0 {
                        return false;
                    }
                    used |= 1 << q;
                    true
                })
            });
            if !eligible {
                break;
            }
            end += 1;
        }
        // A bare preparation followed by an unrelated block can overlap another
        // recognized sequence, such as the first H of a complete QFT.
        if end == start && end < steps.len() {
            return None;
        }
        Some(start..end)
    }

    /// Upper estimate of index construction and lookup storage for a completely
    /// indexed editor run. Excludes the materialized amplitudes and readout.
    /// Uses the execution recognizer without building any lookup tables.
    pub fn full_workspace_bytes(c: &Circuit, step_count: usize) -> Option<u64> {
        let steps = step_count.min(c.steps.len());
        let columns = Self::columns(c, steps)?;
        if columns.end != steps {
            return None;
        }
        let mut terms = 0u64;
        for op in c.steps[columns].iter().flatten() {
            terms += match op.id {
                Gate::CX => 0,
                // A controlled phase expands into three linear parities.
                Gate::CZPow => 3,
                _ => 1,
            };
        }
        let group = size_of::<PhaseGroup>() + c.num_qubits.div_ceil(8) * size_of::<[u64; 256]>();
        // Allow for both growing term lists and their reallocation during construction.
        Some(
            size_of::<Self>() as u64
                + 4 * c.num_qubits as u64
                + 64 * terms
                + terms.div_ceil(64) * group as u64,
        )
    }

    /// Recognize a uniform H preparation and complete columns of T, S, Z, T†, CX and signed quarter-turn controlled phases.
    /// Returns the exclusive end of the indexed prefix. Examines only selected steps.
    pub fn prefix(c: &Circuit, step_count: usize) -> Option<(Self, usize)> {
        let std::ops::Range { start, end } = Self::columns(c, step_count)?;
        let steps = &c.steps;
        let n = c.num_qubits;
        let mut wires: Vec<_> = (0..n).map(|q| 1u32 << q).collect();
        let mut linear = Vec::new();
        let mut pairs = Vec::new();
        for op in steps[start..end].iter().rev().flat_map(|s| s.iter().rev()) {
            let q = op.qubits[0] as usize;
            if op.id == Gate::CX {
                wires[op.qubits[1] as usize] ^= wires[q];
            } else if let Some(quarter) = controlled_quarters(op) {
                pairs.push((wires[q], wires[op.qubits[1] as usize], quarter));
            } else {
                linear.push((
                    wires[q],
                    phase_weight(op).expect("validated phase operation"),
                ));
            }
        }
        let terms = QuadraticPhase::from_terms(linear, pairs).into_parity_masks();
        let groups = terms
            .chunks(64)
            .map(|group| {
                let tables = (0..n.div_ceil(8))
                    .map(|byte| {
                        let masks: [u64; 8] = std::array::from_fn(|b| {
                            group.iter().enumerate().fold(0, |acc, (j, &(m, _))| {
                                acc | ((((m >> (8 * byte + b)) & 1) as u64) << j)
                            })
                        });
                        let mut table = [0; 256];
                        for v in 1usize..256 {
                            table[v] = table[v & (v - 1)] ^ masks[v.trailing_zeros() as usize];
                        }
                        table
                    })
                    .collect();
                let weights = std::array::from_fn(|bit| {
                    group.iter().enumerate().fold(0, |mask, (j, &(_, weight))| {
                        mask | (u64::from((weight >> bit) & 1) << j)
                    })
                });
                PhaseGroup { tables, weights }
            })
            .collect();
        let scale = 2f64.powf(-(n as f64) / 2.);
        let phases = std::array::from_fn(|i| {
            let z = unit_phase(i as u8) * scale;
            Complex32::new(z.re as f32, z.im as f32)
        });
        Some((
            Self {
                groups,
                phases,
                dimension: 1 << n,
            },
            end,
        ))
    }

    /// Heap storage held by the compiled index, excluding any exported amplitudes.
    pub fn retained_bytes(&self) -> usize {
        self.groups.capacity() * size_of::<PhaseGroup>()
            + self
                .groups
                .iter()
                .map(|g| g.tables.capacity() * size_of::<[u64; 256]>())
                .sum::<usize>()
    }

    /// Export all complex amplitudes in basis order.
    pub fn materialize(&self) -> Vec<Complex32> {
        let [group] = self.groups.as_slice() else {
            return (0..self.dimension).map(|i| self.at(i)).collect();
        };
        let tables = &group.tables;
        let mut values = Vec::with_capacity(self.dimension);
        for base in (0..self.dimension).step_by(256) {
            let mut high = base >> 8;
            let mut fixed = 0;
            for table in &tables[1..] {
                fixed ^= table[high & 255];
                high >>= 8;
            }
            for &low in &tables[0][..256.min(self.dimension - base)] {
                values.push(self.phases[group.exponent(fixed ^ low) & 7]);
            }
        }
        values
    }

    /// Query a basis address within the register.
    pub fn amplitude(&self, index: usize) -> Option<Complex32> {
        (index < self.dimension).then(|| self.at(index))
    }

    fn at(&self, index: usize) -> Complex32 {
        debug_assert!(index < self.dimension);
        let exponent: usize = self
            .groups
            .iter()
            .map(|group| {
                let mut address = index;
                let mut parities = 0;
                for table in &group.tables {
                    parities ^= table[address & 255];
                    address >>= 8;
                }
                group.exponent(parities)
            })
            .sum();
        self.phases[exponent & 7]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> Circuit {
        let mut c = Circuit::new(3);
        c.steps = vec![
            vec![Operation::new(Gate::H, vec![2], vec![])],
            vec![
                Operation::new(Gate::H, vec![1], vec![]),
                Operation::new(Gate::H, vec![0], vec![]),
            ],
            vec![Operation::new(Gate::ZPow, vec![0], vec![0.25])],
            vec![Operation::new(Gate::CX, vec![2, 0], vec![])],
            vec![
                Operation::new(Gate::H, vec![1], vec![]),
                Operation::new(Gate::CX, vec![0, 2], vec![]),
            ],
        ];
        c
    }

    #[test]
    fn handoff_preserves_dense_columns_and_reports_authored_error_location() {
        let mut c = fixture();
        assert!(PhaseIndex::prefix(&c, 1).is_none());
        let (index, stop) = PhaseIndex::prefix(&c, 5).unwrap();
        assert_eq!(stop, 4);
        assert!(index.amplitude(8).is_none());
        for step in 0..=6 {
            let ref_vec = c
                .run_prefix(step, &Default::default())
                .final_state_vector
                .unwrap();
            let got = c.run_readout_prefix(step).final_state_vector.unwrap();
            assert!(got.iter().zip(ref_vec).all(|(a, b)| (*a - b).norm() < 2e-7));
        }
        c.steps[4].push(Operation::new(Gate::CX, vec![0, 1], vec![]));
        assert!(c.run_readout_prefix(4).diagnostics.is_empty());
        let result = c.run_readout_prefix(5);
        assert_eq!(
            (result.diagnostics[0].step, result.diagnostics[0].op_index),
            (4, 2)
        );
        assert!(result.final_state_vector.is_none());
    }

    #[test]
    fn weighted_phases_match_dense_across_packed_groups_and_handoff() {
        let mut c = Circuit::new(9);
        c.steps.push(
            (0..9)
                .map(|q| Operation::new(Gate::H, vec![q], vec![]))
                .collect(),
        );
        for round in 0..12 {
            c.steps.push(vec![
                Operation::new(Gate::SqrtZ, vec![0], vec![]),
                Operation::new(Gate::ZPow, vec![1], vec![-0.25]),
                Operation::new(Gate::Z, vec![2], vec![]),
                Operation::new(Gate::ZPow, vec![3], vec![0.25]),
                Operation::new(Gate::ZPow, vec![4], vec![0.5]),
                Operation::new(Gate::ZPow, vec![8], vec![1.0]),
            ]);
            c.steps
                .push(vec![Operation::new(Gate::CX, vec![8, round % 8], vec![])]);
        }
        let end = c.steps.len();
        c.steps.push(vec![Operation::new(Gate::H, vec![8], vec![])]);
        for step in [3, end, end + 1] {
            let (index, stop) = PhaseIndex::prefix(&c, step).unwrap();
            assert_eq!(stop, step.min(end));
            let dense = c
                .run_prefix(step, &Default::default())
                .final_state_vector
                .unwrap();
            let readout = c.run_readout_prefix(step).final_state_vector.unwrap();
            for (i, (&a, b)) in readout.iter().zip(dense).enumerate() {
                assert!((a - b).norm() < 2e-7, "step {step}, basis {i}");
                if step == stop {
                    assert_eq!(index.amplitude(i), Some(a));
                }
            }
        }
        c.steps[end] = vec![Operation::new(Gate::ZPow, vec![1], vec![-0.250001])];
        assert_eq!(PhaseIndex::prefix(&c, end + 1).unwrap().1, end);
    }

    #[test]
    fn controlled_phases_on_xor_masks_match_dense_through_handoff() {
        let mut c = Circuit::new(5);
        c.steps.push(
            (0..5)
                .map(|q| Operation::new(Gate::H, vec![q], vec![]))
                .collect(),
        );
        for (a, b, weight) in [(4, 1, 0.5), (2, 0, -0.5), (1, 3, 0.5)] {
            c.steps
                .push(vec![Operation::new(Gate::CX, vec![a, b], vec![])]);
            c.steps
                .push(vec![Operation::new(Gate::CZPow, vec![a, b], vec![weight])]);
            c.steps
                .push(vec![Operation::new(Gate::ZPow, vec![a], vec![0.25])]);
        }
        let end = c.steps.len();
        c.steps.push(vec![Operation::new(Gate::H, vec![1], vec![])]);
        for depth in 1..=end + 1 {
            let (index, stop) = PhaseIndex::prefix(&c, depth).unwrap();
            assert_eq!(stop, depth.min(end));
            let dense = c
                .run_prefix(depth, &Default::default())
                .final_state_vector
                .unwrap();
            let readout = c.run_readout_prefix(depth).final_state_vector.unwrap();
            for (q, (actual, expected)) in readout.iter().zip(dense).enumerate() {
                assert!((*actual - expected).norm() < 2e-7);
                if stop == depth {
                    assert_eq!(index.amplitude(q), Some(*actual));
                }
            }
        }
    }

    #[test]
    fn inverse_and_repeated_controlled_phases_reduce_modulo_four() {
        let phase = QuadraticPhase::new(
            vec![0, 4, 0],
            vec![(0, 1, -1), (1, 0, 1), (1, 2, -1), (2, 1, -1)],
        );
        assert_eq!(phase.linear(), &[(1, 4)]);
        assert_eq!(phase.pairs(), &[(1, 2, 2)]);
        for x in 0..8 {
            let bit = |q| x & (1u32 << q) != 0;
            let expected = if bit(1) && !bit(2) { 4 } else { 0 };
            assert_eq!(phase.exponent(bit), expected);
        }
    }

    #[test]
    fn authored_input_and_matrix_overrides_are_respected() {
        let mut c = fixture();
        c.initial_preps[0] = Some(QubitPrep::One);
        assert!(PhaseIndex::prefix(&c, 5).is_none());
        c.initial_preps[0] = None;
        c.steps[3][0].matrix = c.registry.eval(&Gate::CZ, &[], &[2, 0]).map(Box::new);
        assert_eq!(PhaseIndex::prefix(&c, 5).unwrap().1, 3);
        let a = c.run_readout_prefix(5).final_state_vector.unwrap();
        let b = c
            .run_prefix(5, &Default::default())
            .final_state_vector
            .unwrap();
        assert!(a.iter().zip(b).all(|(a, b)| (*a - b).norm() < 2e-7));
        c.steps[0][0].qubits[0] = 3;
        assert!(PhaseIndex::prefix(&c, 5).is_none());
    }
}
