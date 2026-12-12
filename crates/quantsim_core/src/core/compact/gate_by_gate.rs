//! Gate-by-gate sampling (Bravyi, Gosset & Liu, PRL 128, 220503).
mod joint;

use super::{blocks, Circuit, Gate, ValidationError};
use crate::{types::QubitPrep, BasisIndex};
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng, SeedableRng};
use smallvec::{smallvec, SmallVec};
use std::num::NonZeroUsize;

/// A prepared snapshot of an authored prefix for gate-by-gate sampling.
/// Each shot starts from the input distribution. Gates update only their
/// target bits, using the conditional probabilities from physical amplitudes.
pub struct GateByGateSampler {
    prefix: Circuit,
    column_ends: Vec<usize>,
    mixing: Vec<MixingStep>,
    ones: u128,
    unbiased: u128,
}

struct MixingStep {
    index: usize,
    wire_mask: u128,
    offsets: SmallVec<[u128; 4]>,
}

fn error(message: impl Into<String>) -> ValidationError {
    ValidationError {
        step: 0,
        op_index: 0,
        message: message.into(),
    }
}

fn is_diagonal(gate: &Gate) -> bool {
    matches!(
        gate,
        Gate::Z
            | Gate::SqrtZ
            | Gate::Rz
            | Gate::ZPow
            | Gate::CZ
            | Gate::CZPow
            | Gate::CRz
            | Gate::CCZ
            | Gate::CCZPow
    )
}

impl Circuit {
    /// Prepare an explicit sampler for the first `depth` editor columns.
    /// Accepts product preparations and built-in unitaries on one to three
    /// wires, on registers up to 128 wires. Each prefix amplitude lookup uses
    /// the normal amplitude planner and its own workspace.
    pub fn prepare_gate_by_gate_sampler(
        &self,
        depth: usize,
    ) -> Result<GateByGateSampler, ValidationError> {
        self.validate_compact_input("Gate-by-gate sampling")?;
        if self.num_qubits > 128 {
            return Err(error(
                "Gate-by-gate sampling returns words of up to 128 bits.",
            ));
        }
        self.visit_compact_operations(depth, "Gate-by-gate sampling", |op| {
            if op.id == Gate::Custom {
                return Err(format!(
                    "Gate-by-gate sampling requires a built-in unitary, found {}.",
                    op.id
                ));
            }
            let meta = self
                .registry
                .get_meta(&op.id)
                .ok_or_else(|| format!("Unknown gate {}.", op.id))?;
            let n = meta.arity.as_usize();
            let p = meta.parameter_labels().len();
            if !(1..=3).contains(&n) || n != op.qubits.len() || p != op.params.len() {
                return Err(format!(
                    "Gate {} requires {n} wires and {p} parameters.",
                    op.id
                ));
            }
            Ok(())
        })?;

        let mut prefix = Circuit::new(self.num_qubits);
        let mut ones = 0;
        let mut unbiased = 0;
        for (q, prep) in self.initial_preps.iter().take(self.num_qubits).enumerate() {
            prefix.initial_preps[q] = *prep;
            match prep {
                Some(QubitPrep::One) => ones |= 1u128 << q,
                Some(QubitPrep::Plus | QubitPrep::Minus) => unbiased |= 1u128 << q,
                _ => (),
            }
        }
        let mut column_ends = Vec::new();
        let mut mixing = Vec::new();
        let mut known = !unbiased;
        let mut known_ones = ones;
        for (step, column) in self.steps.iter().take(depth).enumerate() {
            for (op_index, op) in column.iter().enumerate() {
                // Diagonal gates preserve the word distribution. Retain them
                // in the prefix: later interference depends on their phases.
                if !is_diagonal(&op.id) {
                    let mut offsets: SmallVec<[u128; 4]> = smallvec![0];
                    for q in &op.qubits {
                        for i in 0..offsets.len() {
                            offsets.push(offsets[i] | (1u128 << q));
                        }
                    }
                    let wire_mask = *offsets.last().unwrap();
                    if wire_mask & known != 0 {
                        joint::restrict_to_known_inputs(
                            self,
                            op,
                            &mut known,
                            &mut known_ones,
                            &mut offsets,
                        )
                        .map_err(|message| ValidationError {
                            step,
                            op_index,
                            message,
                        })?;
                    }
                    mixing.push(MixingStep {
                        index: prefix.steps.len(),
                        wire_mask,
                        offsets,
                    });
                }
                prefix.steps.push(vec![op.clone()]);
            }
            column_ends.push(prefix.steps.len());
        }
        Ok(GateByGateSampler {
            prefix,
            column_ends,
            mixing,
            ones,
            unbiased,
        })
    }
}

impl GateByGateSampler {
    fn authored_error(&self, flat: usize, message: String) -> ValidationError {
        let step = self.column_ends.partition_point(|&end| end <= flat);
        let begin = step.checked_sub(1).map_or(0, |i| self.column_ends[i]);
        ValidationError {
            step,
            op_index: flat - begin,
            message,
        }
    }

    fn allocate_words(&self, shots: u32) -> Result<Vec<u128>, ValidationError> {
        let mut words = Vec::new();
        words
            .try_reserve_exact(shots as usize)
            .map_err(|_| error("Cannot allocate gate-by-gate sample output."))?;
        words.resize(shots as usize, self.ones);
        Ok(words)
    }

    fn sample_input(&self, word: &mut u128, rng: &mut StdRng) {
        if self.unbiased != 0 {
            *word |= rng.gen::<u128>() & self.unbiased;
        }
    }

    /// Draw independent computational-basis words (q0 is the least significant bit).
    /// `batch_size` limits simultaneous trajectories sharing a prefix lookup.
    /// The random stream for each shot is independent of batch size. Floating-point
    /// contraction order can affect draws at probability boundaries.
    pub fn sample(
        &self,
        shots: u32,
        seed: u64,
        batch_size: NonZeroUsize,
    ) -> Result<Vec<u128>, ValidationError> {
        let mut rng = StdRng::seed_from_u64(seed);
        let mut words = self.allocate_words(shots)?;
        if self.mixing.is_empty() {
            for word in &mut words {
                self.sample_input(word, &mut rng);
            }
            return Ok(words);
        }
        // Bound the largest single query even if the caller allows a very
        // large batch. Up to eight addresses are needed for a three-wire gate.
        let arity_rows = self
            .mixing
            .iter()
            .map(|step| step.offsets.len())
            .max()
            .unwrap();
        let width = batch_size.get().min(blocks::MAX_QUERIES / arity_rows);
        for chunk in words.chunks_mut(width) {
            let mut streams = Vec::with_capacity(chunk.len());
            for word in chunk.iter_mut() {
                self.sample_input(word, &mut rng);
                streams.push(rng.clone());
                // Reserve the same random variates as serial, shot-major draws.
                for _ in &self.mixing {
                    let _ = rng.gen::<f64>();
                }
            }
            let mut requests = Vec::with_capacity(chunk.len());
            let mut addresses = Vec::new();
            for step in &self.mixing {
                let offsets = &step.offsets;
                let mask = step.wire_mask;
                if let [only] = offsets.as_slice() {
                    for (word, rng) in chunk.iter_mut().zip(&mut streams) {
                        *word = (*word & !mask) | only;
                        // Keep the draw that the unpruned sampler made at this gate.
                        let _ = rng.gen::<f64>();
                    }
                    continue;
                }
                requests.clear();
                requests.extend(chunk.iter().enumerate().map(|(i, word)| (word & !mask, i)));
                requests.sort_unstable();
                addresses.clear();
                for group in requests.chunk_by(|a, b| a.0 == b.0) {
                    addresses.extend(
                        offsets
                            .iter()
                            .map(|offset| BasisIndex::from(group[0].0 | offset)),
                    );
                }
                let batch = self
                    .prefix
                    .amplitudes_prefix(step.index + 1, &addresses)
                    .map_err(|e| self.authored_error(e.step, e.message))?;
                for (group, amplitudes) in requests
                    .chunk_by(|a, b| a.0 == b.0)
                    .zip(batch.amplitudes().chunks_exact(offsets.len()))
                {
                    let probabilities = conditional(amplitudes).ok_or_else(|| {
                        self.authored_error(
                            step.index,
                            format!(
                                "Undefined conditional probability for output group {}.",
                                group[0].0
                            ),
                        )
                    })?;
                    for &(base, i) in group {
                        let index = draw_index(&probabilities, streams[i].gen());
                        chunk[i] = base | offsets[index];
                    }
                }
            }
        }
        Ok(words)
    }
}

fn draw_index(probabilities: &[f64], draw: f64) -> usize {
    let mut cumulative = 0.;
    let mut last_positive = 0;
    for (i, &p) in probabilities.iter().enumerate() {
        if p > 0. {
            last_positive = i;
            cumulative += p;
            if draw < cumulative {
                break;
            }
        }
    }
    last_positive
}

fn conditional(amplitudes: &[Complex64]) -> Option<SmallVec<[f64; 8]>> {
    let mut weights: SmallVec<[f64; 8]> = amplitudes.iter().map(|value| value.norm()).collect();
    let scale = weights.iter().copied().fold(0., f64::max);
    if scale == 0. || weights.iter().any(|w| !w.is_finite()) {
        return None;
    }
    for w in &mut weights {
        *w = (*w / scale).powi(2);
    }
    let total: f64 = weights.iter().sum();
    for w in &mut weights {
        *w /= total;
    }
    Some(weights)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Operation, Param};

    fn size(v: usize) -> NonZeroUsize {
        NonZeroUsize::new(v).unwrap()
    }

    #[test]
    fn product_preparations_keep_their_phase_at_the_next_gate() {
        let mut c = Circuit::new(4);
        c.initial_preps = vec![
            Some(QubitPrep::One),
            Some(QubitPrep::Plus),
            Some(QubitPrep::Minus),
            None,
        ];
        c.steps.push(vec![
            Operation::new(Gate::H, vec![1], vec![]),
            Operation::new(Gate::H, vec![2], vec![]),
        ]);
        let input = c
            .prepare_gate_by_gate_sampler(0)
            .unwrap()
            .sample(512, 31, size(4))
            .unwrap();
        assert!(input.iter().all(|&w| [1, 3, 5, 7].contains(&w)));
        for w in [1, 3, 5, 7] {
            assert!((80..175).contains(&input.iter().filter(|&&v| v == w).count()));
        }
        assert_eq!(
            c.prepare_gate_by_gate_sampler(1)
                .unwrap()
                .sample(128, 31, size(16))
                .unwrap(),
            vec![5; 128]
        );
    }

    #[test]
    fn prefixes_keep_their_own_snapshot_and_validate_only_authored_inputs_in_scope() {
        let mut c = Circuit::new(128);
        c.steps
            .push(vec![Operation::new(Gate::X, vec![127], vec![])]);
        c.steps
            .push(vec![Operation::new(Gate::Rz, vec![127], vec![])]); // missing angle
        let plan = c.prepare_gate_by_gate_sampler(1).unwrap();
        c.steps[0].clear();
        assert_eq!(plan.sample(4, 3, size(9)).unwrap(), vec![1u128 << 127; 4]);
        assert!(plan.sample(0, 4, size(3)).unwrap().is_empty());
        let err = c.prepare_gate_by_gate_sampler(2).err().unwrap();
        assert_eq!((err.step, err.op_index), (1, 0));
        c.steps[1][0].params.push(Param::Scalar(f32::NAN));
        assert!(c.prepare_gate_by_gate_sampler(2).is_err());
        c.steps[1] = vec![
            Operation::new(Gate::H, vec![1], vec![]),
            Operation::new(Gate::X, vec![1], vec![]),
        ];
        assert_eq!(c.prepare_gate_by_gate_sampler(2).err().unwrap().op_index, 1);
        assert!(Circuit::new(129).prepare_gate_by_gate_sampler(0).is_err());
    }

    #[test]
    fn excitation_transfer_preserves_physical_wire_order() {
        let mut c = Circuit::new(3);
        c.initial_preps[2] = Some(QubitPrep::One);
        c.steps
            .push(vec![Operation::new(Gate::MOVE, vec![2, 0], vec![])]);
        assert_eq!(
            c.prepare_gate_by_gate_sampler(1)
                .unwrap()
                .sample(16, 11, size(4))
                .unwrap(),
            vec![1; 16]
        );
    }

    #[test]
    fn support_propagates_basis_bits_and_keeps_small_nonzero_rows() {
        let mut c = Circuit::new(4);
        c.initial_preps[3] = Some(QubitPrep::Minus);
        c.steps = vec![
            vec![Operation::new(Gate::X, vec![2], vec![])],
            vec![Operation::new(Gate::CCNOT, vec![3, 2, 0], vec![])],
            vec![Operation::new(Gate::SWAP, vec![2, 1], vec![])],
            vec![Operation::new(Gate::FSim, vec![2, 1], vec![1e-8, 0.7])],
            vec![Operation::new(Gate::CX, vec![0, 1], vec![])],
            vec![Operation::new(Gate::CZ, vec![3, 0], vec![])],
            vec![Operation::new(Gate::H, vec![3], vec![])],
        ];
        let plan = c.prepare_gate_by_gate_sampler(c.steps.len()).unwrap();
        let rows: Vec<_> = plan.mixing.iter().map(|s| s.offsets.as_slice()).collect();
        assert_eq!(rows[0], [4]);
        // Unknown q3 controls the flip of q0, while q2 stays one.
        assert_eq!(rows[1], [4, 13]);
        assert_eq!(rows[2], [2]);
        assert_eq!(rows[3], [4, 2]);
        assert_eq!(rows[4].len(), 4);
        for step in &plan.mixing {
            let dense = c.run_prefix(step.index + 1, &Default::default());
            assert!(dense.diagnostics.is_empty());
            for (word, &probability) in dense.final_probabilities.iter().enumerate() {
                if !step.offsets.contains(&(word as u128 & step.wire_mask)) {
                    assert_eq!(probability, 0.0, "gate {} word {word}", step.index);
                }
            }
            for base in (0..16u128).filter(|word| word & step.wire_mask == 0) {
                let words: Vec<_> = step.offsets.iter().map(|offset| base | offset).collect();
                let masses: Vec<_> = words
                    .iter()
                    .map(|&word| f64::from(dense.final_probabilities[word as usize]))
                    .collect();
                let total: f64 = masses.iter().sum();
                if total > 0.0 {
                    let addresses: Vec<_> = words.into_iter().map(BasisIndex::from).collect();
                    let batch = plan
                        .prefix
                        .amplitudes_prefix(step.index + 1, &addresses)
                        .unwrap();
                    let probabilities = conditional(batch.amplitudes()).unwrap();
                    for (actual, mass) in probabilities.into_iter().zip(masses) {
                        assert!((actual - mass / total).abs() < 2e-7);
                    }
                }
            }
        }
    }

    #[test]
    fn overlapping_prefix_queries_do_not_share_random_choices() {
        let mut c = Circuit::new(3);
        c.steps.push(vec![Operation::new(Gate::H, vec![2], vec![])]);
        c.steps
            .push(vec![Operation::new(Gate::CX, vec![2, 0], vec![])]);
        c.steps
            .push(vec![Operation::new(Gate::Ry, vec![1], vec![0.83])]);
        let plan = c.prepare_gate_by_gate_sampler(3).unwrap();
        let samples = plan.sample(179, 9719, size(1)).unwrap();
        assert!(samples.iter().all(|&w| w & 1 == (w >> 2) & 1));
        assert!(samples.contains(&2) && samples.contains(&7));
        for width in [2, 15, 64, 201] {
            assert_eq!(samples, plan.sample(179, 9719, size(width)).unwrap());
        }
    }
}
