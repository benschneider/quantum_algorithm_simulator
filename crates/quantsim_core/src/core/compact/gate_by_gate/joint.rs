//! Resample the joint support of gates on disjoint wires in an authored column.
mod join;
mod prefix_reads;
mod product;
use prefix_reads::PrefixReads;
use product::JointGroup;

use super::{conditional, draw_index, error, is_diagonal, GateByGateSampler};
use crate::{
    circuit::{Circuit, ValidationError},
    types::{Gate, Operation},
};
use rand::{rngs::StdRng, Rng, SeedableRng};
use smallvec::SmallVec;
use std::{num::NonZeroUsize, ops::Range};

// Each connected component of the input/output support graph is a unitary
// block. Its total Born mass is conserved even with the exterior bits fixed.
struct GateSectors {
    wires: SmallVec<[u32; 3]>,
    wire_mask: u128,
    offsets: SmallVec<[u128; 2]>,
    rows_by_input: [u8; 8],
    max_rows: usize,
}

impl GateSectors {
    fn prepare(circuit: &Circuit, op: &Operation) -> Result<Self, String> {
        let mut wires: SmallVec<[_; 3]> = op.qubits.iter().copied().collect();
        wires.sort_unstable();
        let width = 1 << wires.len();
        let wire_mask = wires.iter().fold(0, |mask, q| mask | (1u128 << q));
        // Registry matrices index local bits in ascending physical wire order,
        // with the first wire the most significant local bit.
        let offsets = (0..width)
            .map(|row| {
                wires
                    .iter()
                    .rev()
                    .enumerate()
                    .fold(0, |word, (i, q)| word | ((((row >> i) & 1) as u128) << q))
            })
            .collect();
        let mut rows_by_input = [0u8; 8];
        let columns = &mut rows_by_input[..width];
        if is_diagonal(&op.id) {
            for (col, rows) in columns.iter_mut().enumerate() {
                *rows = 1 << col;
            }
        } else if op.params.is_empty() {
            let matrix = circuit
                .registry
                .eval(&op.id, &op.params, &op.qubits)
                .ok_or_else(|| format!("Missing matrix for {}.", op.id))?
                .to_dmatrix();
            for (col, rows) in columns.iter_mut().enumerate() {
                for row in 0..width {
                    let z = matrix[(row, col)];
                    if z.re != 0. || z.im != 0. {
                        *rows |= 1 << row;
                    }
                }
            }
        } else {
            // Use family-wide support. A small rotation can have tiny,
            // nonzero amplitudes, so pruning by a numerical threshold is unsafe.
            for (col, rows) in columns.iter_mut().enumerate() {
                *rows = match op.id {
                    Gate::FSim if col == 1 || col == 2 => 0b0110,
                    Gate::FSim => 1 << col,
                    Gate::CXPow | Gate::CYPow => {
                        let (control, target) = if op.qubits[0] < op.qubits[1] {
                            (2, 1)
                        } else {
                            (1, 2)
                        };
                        if col & control != 0 {
                            (1 << col) | (1 << (col ^ target))
                        } else {
                            1 << col
                        }
                    }
                    _ => ((1u16 << width) - 1) as u8,
                };
            }
        }
        // Columns sharing any row belong to the same connected component.
        let support = rows_by_input;
        let mut max_rows = 0;
        for rows in &mut rows_by_input[..width] {
            if *rows == 0 {
                return Err(format!("Empty column in gate {}.", op.id));
            }
            loop {
                let previous = *rows;
                for &other in &support[..width] {
                    if *rows & other != 0 {
                        *rows |= other;
                    }
                }
                if *rows == previous {
                    break;
                }
            }
            max_rows = max_rows.max(rows.count_ones() as usize);
        }
        Ok(Self {
            wires,
            wire_mask,
            offsets,
            rows_by_input,
            max_rows,
        })
    }

    fn local_index(&self, word: u128) -> usize {
        self.wires
            .iter()
            .fold(0usize, |row, q| (row << 1) | ((word >> q) & 1) as usize)
    }

    fn extend_words(&self, before: u128, words: &mut Vec<u128>) {
        let rows = self.rows_by_input[self.local_index(before)];
        for i in 0..words.len() {
            let exterior = words[i] & !self.wire_mask;
            let mut remaining = rows;
            words[i] = exterior | self.offsets[remaining.trailing_zeros() as usize];
            remaining &= remaining - 1;
            while remaining != 0 {
                words.push(exterior | self.offsets[remaining.trailing_zeros() as usize]);
                remaining &= remaining - 1;
            }
        }
    }
}

/// Propagate definite computational-basis bits using the gate support. A row
/// absent from every compatible input column has zero amplitude for every
/// exterior address, including when the other wires are entangled.
pub(super) fn restrict_to_known_inputs(
    circuit: &Circuit,
    op: &Operation,
    known: &mut u128,
    ones: &mut u128,
    offsets: &mut SmallVec<[u128; 4]>,
) -> Result<(), String> {
    let gate = GateSectors::prepare(circuit, op)?;
    let known_inputs = *known & gate.wire_mask;
    let mut rows = 0;
    for (input, &bits) in gate.offsets.iter().enumerate() {
        if (bits ^ *ones) & known_inputs == 0 {
            rows |= gate.rows_by_input[input];
        }
    }
    if rows == 0 {
        return Err(format!("No reachable output for gate {}.", op.id));
    }
    let mut any = 0;
    let mut all = gate.wire_mask;
    // Keep the original physical enumeration order for seeded sampling.
    offsets.retain(|bits| {
        let row = gate.local_index(*bits);
        if rows & (1 << row) == 0 {
            return false;
        }
        any |= *bits;
        all &= *bits;
        true
    });
    *known = (*known & !gate.wire_mask) | (gate.wire_mask & !(any ^ all));
    *ones = (*ones & !gate.wire_mask) | all;
    Ok(())
}

fn column_groups(sectors: &[GateSectors], ends: &[usize], max_gates: usize) -> Vec<Range<usize>> {
    let mut groups = Vec::new();
    let mut start = 0;
    for &end in ends {
        while start < end {
            let mut next = start + 1;
            let mut rows = sectors[start].max_rows;
            while next < end && next - start < max_gates {
                rows *= sectors[next].max_rows;
                if rows > 1 << max_gates {
                    break;
                }
                next += 1;
            }
            groups.push(start..next);
            start = next;
        }
    }
    groups
}

fn candidate_words(gates: &[GateSectors], word: u128, candidates: &mut Vec<u128>) {
    candidates.clear();
    candidates.push(word);
    for gate in gates {
        gate.extend_words(word, candidates);
    }
}

impl JointGroup {
    fn local_probabilities(&self, words: &[u128]) -> Option<SmallVec<[f64; 16]>> {
        if let Some(p) = self.fragments.as_ref().and_then(|s| s.probabilities(words)) {
            return Some(p);
        }
        let a = self.join.as_ref()?.amplitudes(words, self.gates.end)?;
        Some(conditional(&a)?.into_iter().collect())
    }
}

impl GateByGateSampler {
    fn joint_groups(
        &self,
        limit: usize,
    ) -> Result<(Vec<GateSectors>, Vec<JointGroup>), ValidationError> {
        let sectors = self
            .prefix
            .steps
            .iter()
            .enumerate()
            .map(|(t, step)| {
                GateSectors::prepare(&self.prefix, &step[0])
                    .map_err(|message| self.authored_error(t, message))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let groups = column_groups(&sectors, &self.column_ends, limit);
        let mut groups = product::prepare(&self.prefix, &sectors, groups);
        if !groups.iter().any(|g| {
            g.probabilities.is_none() && sectors[g.gates.clone()].iter().any(|s| s.max_rows > 1)
        }) {
            return Ok((sectors, groups));
        }
        if let Some(mut tracker) = crate::core::grouped::fragments::Tracker::new(&self.prefix) {
            let mut join = None;
            'groups: for group in &mut groups {
                let mut varying = 0;
                for i in group.gates.clone() {
                    let gate = &sectors[i];
                    if tracker.crossing(&self.prefix, &self.prefix.steps[i][0]) {
                        let col = self.column_ends.partition_point(|&end| end <= i);
                        let end = self.column_ends[col];
                        if sectors[group.gates.start..end]
                            .iter()
                            .any(|s| s.max_rows > 1)
                        {
                            join = join::Join::prepare(&mut tracker, &self.prefix, i, end)
                                .map(|j| (i, end, std::rc::Rc::new(j)));
                        }
                    }
                    if !tracker.advance(&self.prefix, &self.prefix.steps[i][0], gate.wire_mask) {
                        break 'groups;
                    }
                    if gate.max_rows > 1 {
                        varying |= gate.wire_mask;
                    }
                }
                if group.probabilities.is_none() {
                    group.fragments = tracker.capture(varying);
                }
                if tracker.finished() {
                    break;
                }
            }
            if let Some((i, end, join)) = join {
                for group in &mut groups {
                    if group.gates.end > i
                        && group.gates.end <= end
                        && group.fragments.is_none()
                        && group.probabilities.is_none()
                    {
                        group.join = Some(join.clone());
                    }
                }
            }
        }
        Ok((sectors, groups))
    }

    /// Draw computational-basis words (q0 is bit 0), one trajectory at a time.
    /// Each update groups up to `max_gates` (1 through 4) disjoint operations
    /// from one authored column. Joint prefix queries preserve correlations
    /// and singleton output sectors advance without a lookup or random draw.
    /// The seed and group limit together determine the random stream, which
    /// can differ from [`Self::sample`].
    pub fn sample_joint(
        &self,
        shots: u32,
        seed: u64,
        max_gates: NonZeroUsize,
    ) -> Result<Vec<u128>, ValidationError> {
        let limit = max_gates.get();
        if limit > 4 {
            return Err(error("Joint sampling accepts 1 to 4 gates per update."));
        }
        let mut words = self.allocate_words(shots)?;
        let mut rng = StdRng::seed_from_u64(seed);
        if shots == 0 || self.mixing.is_empty() {
            for word in &mut words {
                self.sample_input(word, &mut rng);
            }
            return Ok(words);
        }

        let (sectors, groups) = self.joint_groups(limit)?;
        let mut candidates = Vec::new();
        let mut reads = PrefixReads::default();
        for word in &mut words {
            self.sample_input(word, &mut rng);
            for group in &groups {
                candidate_words(&sectors[group.gates.clone()], *word, &mut candidates);
                if candidates.len() == 1 {
                    *word = candidates[0];
                    continue;
                }
                if let Some(p) = &group.probabilities {
                    *word = candidates[draw_index(p, rng.gen())];
                    continue;
                }
                if let Some(p) = group.local_probabilities(&candidates) {
                    *word = candidates[draw_index(&p, rng.gen())];
                    continue;
                }
                let batch = reads.read(self, group.gates.end, &candidates)?;
                let probabilities = conditional(batch.amplitudes()).ok_or_else(|| {
                    self.authored_error(
                        group.gates.end - 1,
                        format!(
                            "Undefined joint conditional after sampling input {}.",
                            *word
                        ),
                    )
                })?;
                *word = candidates[draw_index(&probabilities, rng.gen())];
            }
        }
        Ok(words)
    }
    /// Draw one joint shot per supplied seed, preserving input order. Each
    /// trajectory uses the random stream of a separate one-shot `sample_joint`
    /// call. Floating-point contraction order can affect boundary draws.
    /// `batch_size` limits how many trajectories share one prefix lookup.
    /// Several batches can advance through the same gate group to reuse a plan.
    pub fn sample_joint_seeds(
        &self,
        seeds: &[u64],
        max_gates: NonZeroUsize,
        batch_size: NonZeroUsize,
    ) -> Result<Vec<u128>, ValidationError> {
        let limit = max_gates.get();
        if limit > 4 {
            return Err(error("Joint sampling accepts 1 to 4 gates per update."));
        }
        let mut words = Vec::new();
        words
            .try_reserve_exact(seeds.len())
            .map_err(|_| error("Cannot allocate joint sample output."))?;
        if seeds.is_empty() || self.mixing.is_empty() {
            for &seed in seeds {
                let mut word = self.ones;
                self.sample_input(&mut word, &mut StdRng::seed_from_u64(seed));
                words.push(word);
            }
            return Ok(words);
        }
        let (sectors, groups) = self.joint_groups(limit)?;
        // A three-wire gate can have eight outputs even at group limit one.
        let width = batch_size
            .get()
            .min(super::blocks::MAX_QUERIES / (1 << limit).max(8));
        let mut candidates = Vec::new();
        let mut row_words = Vec::new();
        let mut queries = Vec::new();
        let mut reads = PrefixReads::default();
        let mut rows = Vec::new();
        // Keep up to 16 trajectories in flight for narrow lookups so calls at
        // the same prefix can reuse the contraction order. A tile holds whole
        // batches to preserve the original address sets, including the tail.
        let tile = width * (16 / width).max(1);
        for chunk in seeds.chunks(tile) {
            let start = words.len();
            let mut streams = Vec::with_capacity(chunk.len());
            for &seed in chunk {
                let mut rng = StdRng::seed_from_u64(seed);
                let mut word = self.ones;
                self.sample_input(&mut word, &mut rng);
                words.push(word);
                streams.push(rng);
            }
            let tile_words = &mut words[start..];
            for group in &groups {
                for (chunk_words, streams) in
                    tile_words.chunks_mut(width).zip(streams.chunks_mut(width))
                {
                    row_words.clear();
                    rows.clear();
                    for (shot, word) in chunk_words.iter_mut().enumerate() {
                        candidate_words(&sectors[group.gates.clone()], *word, &mut candidates);
                        if candidates.len() == 1 {
                            *word = candidates[0];
                        } else if let Some(p) = &group.probabilities {
                            *word = candidates[draw_index(p, streams[shot].gen())];
                        } else if let Some(p) = group.local_probabilities(&candidates) {
                            *word = candidates[draw_index(&p, streams[shot].gen())];
                        } else {
                            let begin = row_words.len();
                            row_words.extend_from_slice(&candidates);
                            rows.push((shot, begin..row_words.len()));
                        }
                    }
                    if rows.is_empty() {
                        continue;
                    }
                    queries.clear();
                    queries.extend_from_slice(&row_words);
                    queries.sort_unstable();
                    queries.dedup();
                    let batch = reads.read(self, group.gates.end, &queries)?;
                    for (shot, range) in &rows {
                        let outputs = &row_words[range.clone()];
                        let values: SmallVec<[_; 16]> = outputs
                            .iter()
                            .map(|word| batch.amplitudes()[queries.binary_search(word).unwrap()])
                            .collect();
                        let probabilities = conditional(&values).ok_or_else(|| {
                            self.authored_error(
                                group.gates.end - 1,
                                format!(
                                    "Undefined joint conditional after sampling input {}.",
                                    chunk_words[*shot]
                                ),
                            )
                        })?;
                        chunk_words[*shot] =
                            outputs[draw_index(&probabilities, streams[*shot].gen())];
                    }
                }
            }
        }
        Ok(words)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::QubitPrep;

    fn op(gate: Gate, wires: &[u32]) -> Operation {
        Operation::new(gate, wires.to_vec(), vec![])
    }

    fn limit(n: usize) -> NonZeroUsize {
        NonZeroUsize::new(n).unwrap()
    }

    #[test]
    fn joint_draws_follow_physical_words_and_skip_deterministic_draws() {
        let mut c = Circuit::new(4);
        c.steps = vec![
            vec![op(Gate::X, &[2])],
            vec![op(Gate::H, &[3]), op(Gate::H, &[0])],
            vec![op(Gate::CX, &[3, 1])],
        ];
        let plan = c.prepare_gate_by_gate_sampler(3).unwrap();
        let mut rng = StdRng::seed_from_u64(311);
        // Expanding H3 first then H0 enumerates [0,8,1,9]. X2 always
        // contributes 4 and CX copies the measured q3 value to q1.
        let expected: Vec<_> = (0..73)
            .map(|_| [4, 14, 5, 15][(4. * rng.gen::<f64>()) as usize])
            .collect();
        for width in 2..=4 {
            assert_eq!(plan.sample_joint(73, 311, limit(width)).unwrap(), expected);
        }
        assert_eq!(plan.sample_joint(5, 311, limit(2)).unwrap(), expected[..5]);
        assert!(plan.sample_joint(0, 311, limit(4)).unwrap().is_empty());
        assert!(plan.sample_joint(0, 311, limit(5)).is_err());
    }

    #[test]
    fn joint_interference_respects_columns_and_cross_gate_correlations() {
        let mut c = Circuit::new(4);
        c.steps = vec![
            vec![op(Gate::H, &[3])],
            vec![op(Gate::CX, &[3, 0])],
            vec![],
            vec![op(Gate::Z, &[0])],
            vec![op(Gate::H, &[3]), op(Gate::H, &[0])],
        ];
        let plan = c.prepare_gate_by_gate_sampler(5).unwrap();
        // Z turns Phi+ into Phi-. H on both Bell wires turns it into Psi+.
        for width in 1..=4 {
            let shots = plan.sample_joint(97, 25, limit(width)).unwrap();
            assert!(shots.iter().all(|&word| word == 1 || word == 8));
            let ones = shots.iter().filter(|&&word| word == 1).count();
            assert!((30..70).contains(&ones));
        }
        let sectors: Vec<_> = c
            .steps
            .iter()
            .flatten()
            .map(|gate| GateSectors::prepare(&c, gate).unwrap())
            .collect();
        assert_eq!(
            column_groups(&sectors, &plan.column_ends, 4),
            [0..1, 1..2, 2..3, 3..5]
        );
    }

    #[test]
    fn joint_uses_product_input_phase_and_preserves_high_wires() {
        let mut c = Circuit::new(128);
        c.initial_preps[127] = Some(QubitPrep::One);
        c.initial_preps[1] = Some(QubitPrep::Minus);
        c.initial_preps[3] = Some(QubitPrep::Plus);
        c.steps = vec![
            vec![op(Gate::H, &[1]), op(Gate::H, &[3])],
            vec![op(Gate::MOVE, &[127, 125])],
        ];
        let input = c.prepare_gate_by_gate_sampler(0).unwrap();
        assert_eq!(
            input.sample_joint(37, 311, limit(4)).unwrap(),
            input.sample(37, 311, limit(1)).unwrap()
        );
        let plan = c.prepare_gate_by_gate_sampler(2).unwrap();
        assert_eq!(
            plan.sample_joint(9, 3, limit(4)).unwrap(),
            vec![(1u128 << 125) | 2; 9]
        );
        let seeds = [0, 11, 97, 1, 11];
        assert_eq!(
            plan.sample_joint_seeds(&seeds, limit(4), limit(3)).unwrap(),
            vec![(1u128 << 125) | 2; seeds.len()]
        );
    }

    #[test]
    fn batched_joint_draws_match_independent_serial_streams() {
        let mut c = Circuit::new(5);
        c.initial_preps[4] = Some(QubitPrep::Minus);
        c.steps = vec![
            vec![op(Gate::H, &[0]), op(Gate::H, &[2])],
            vec![op(Gate::CX, &[2, 1])],
            vec![
                Operation::new(Gate::FSim, vec![4, 0], vec![0.45, -0.17]),
                op(Gate::H, &[1]),
            ],
            vec![op(Gate::CCNOT, &[1, 4, 3]), op(Gate::H, &[2])],
            vec![op(Gate::H, &[4])],
        ];
        // Cross a trajectory tile and leave a partial final batch.
        let seeds: Vec<_> = [77, 3, 102, 77, u64::MAX, 9, 0]
            .into_iter()
            .chain(10..31)
            .collect();
        for depth in [0, 3, 5] {
            let sampler = c.prepare_gate_by_gate_sampler(depth).unwrap();
            for gates in 1..=4 {
                let serial: Vec<_> = seeds
                    .iter()
                    .map(|&seed| sampler.sample_joint(1, seed, limit(gates)).unwrap()[0])
                    .collect();
                for width in [1, 3, usize::MAX] {
                    assert_eq!(
                        sampler
                            .sample_joint_seeds(&seeds, limit(gates), limit(width))
                            .unwrap(),
                        serial
                    );
                }
            }
        }
        let sampler = c.prepare_gate_by_gate_sampler(5).unwrap();
        assert!(sampler
            .sample_joint_seeds(&[], limit(4), limit(1))
            .unwrap()
            .is_empty());
        assert!(sampler.sample_joint_seeds(&[], limit(5), limit(1)).is_err());
    }

    #[test]
    fn product_laws_follow_swaps_and_stop_at_entanglement() {
        let mut c = Circuit::new(4);
        c.initial_preps[0] = Some(QubitPrep::Plus);
        c.initial_preps[2] = Some(QubitPrep::Minus);
        c.steps = vec![
            vec![op(Gate::H, &[2]), op(Gate::H, &[3])],
            vec![op(Gate::CX, &[0, 1])],
            vec![op(Gate::SWAP, &[0, 2])],
            vec![op(Gate::H, &[0])],
            vec![op(Gate::H, &[2]), op(Gate::H, &[1])],
        ];
        let plan = c.prepare_gate_by_gate_sampler(5).unwrap();
        let (_, groups) = plan.joint_groups(2).unwrap();
        // H|-> = |1>. The first gate varies fastest in candidate_words.
        let p = groups[0].probabilities.as_deref().unwrap();
        for (&got, want) in p.iter().zip([0., 0.5, 0., 0.5]) {
            assert!((got - want).abs() < 1e-14);
        }
        assert!(groups[3].probabilities.is_some());
        // The Bell pair moved from (0,1) to (2,1). Its H outcomes correlate.
        assert!(groups[4].probabilities.is_none());
        let words = plan.sample_joint(128, 311, limit(2)).unwrap();
        assert!(words.iter().all(|w| (w >> 1) & 1 == (w >> 2) & 1));
    }

    #[test]
    fn fragment_limit_retires_only_the_touched_component() {
        let mut c = Circuit::new(15);
        c.steps.push(vec![op(Gate::H, &[0]), op(Gate::H, &[13])]);
        c.steps.push(vec![op(Gate::CX, &[13, 14])]);
        for q in 0..11 {
            c.steps.push(vec![op(Gate::CX, &[q, q + 1])]);
        }
        c.steps.extend([
            vec![op(Gate::H, &[0])],
            vec![op(Gate::CX, &[11, 12])],
            vec![op(Gate::H, &[12])],
            vec![op(Gate::H, &[13])],
            vec![op(Gate::H, &[14])],
        ]);
        let sampler = c.prepare_gate_by_gate_sampler(c.steps.len()).unwrap();
        let (_, groups) = sampler.joint_groups(1).unwrap();
        let tail = &groups[groups.len() - 5..];
        assert!(tail[0].fragments.is_some()); // Twelve-wire GHZ.
        assert!(tail[2].fragments.is_none()); // CX joined the thirteenth wire.
        assert!(tail[3].fragments.is_some() && tail[4].fragments.is_some());
        let p = tail[4]
            .fragments
            .as_ref()
            .unwrap()
            .probabilities(&[0, 1 << 14])
            .unwrap();
        assert_eq!(&p[..], &[1.0, 0.0]); // H⊗H preserves the spectator Bell pair.
    }

    #[test]
    fn joining_layer_preserves_phases_and_operand_order_then_hands_off() {
        let mut c = Circuit::new(14);
        c.steps.push(
            (0..14)
                .map(|q| Operation::new(Gate::Ry, vec![q], vec![0.47 + q as f32 * 0.081]))
                .collect(),
        );
        // Create two entangled seven-wire states with complex amplitudes.
        for i in 0..6 {
            c.steps.push(vec![
                op(Gate::CX, &[i + 1, i]),
                op(Gate::CX, &[7 + i, 8 + i]),
            ]);
        }
        c.steps.push(
            (0..14)
                .map(|q| Operation::new(Gate::Rz, vec![q], vec![0.13 + q as f32 * 0.057]))
                .collect(),
        );
        c.steps.push(vec![
            Operation::new(Gate::FSim, vec![9, 3], vec![0.64, -0.32]),
            Operation::new(Gate::CXPow, vec![12, 1], vec![0.47]),
            op(Gate::CCNOT, &[11, 4, 2]),
            Operation::new(Gate::FSim, vec![8, 5], vec![-0.29, 0.73]),
            op(Gate::H, &[6]),
        ]);
        let sampler = c.prepare_gate_by_gate_sampler(c.steps.len()).unwrap();
        let (_, groups) = sampler.joint_groups(2).unwrap();
        let group = groups.last().unwrap();
        let join = group.join.as_ref().expect("factor join admitted");
        let expected = c.run(&Default::default()).final_state_vector.unwrap();
        // Traverse the full address range with an odd stride. Each candidate
        // exercises both gate-row phase and the grouping's physical bit order.
        for i in 0..256u128 {
            let w = (4051 * i) & 0x3fff;
            let z = expected[w as usize];
            let got = join.amplitudes(&[w], group.gates.end).unwrap()[0];
            assert!((got - num_complex::Complex64::new(z.re.into(), z.im.into())).norm() < 3e-7);
        }
        c.steps.push(vec![op(Gate::H, &[9])]);
        let sampler = c.prepare_gate_by_gate_sampler(c.steps.len()).unwrap();
        let (_, groups) = sampler.joint_groups(2).unwrap();
        let tail = groups.last().unwrap();
        assert!(tail.join.is_none() && tail.fragments.is_none() && tail.probabilities.is_none());
    }

    #[test]
    fn small_nonzero_rotations_keep_their_structural_support() {
        let c = Circuit::new(3);
        for (gate, wires, params, expected) in [
            (Gate::FSim, [2, 0], vec![1e-20, 0.3], [1, 6, 6, 8]),
            (Gate::CXPow, [0, 2], vec![1e-20], [1, 2, 12, 12]),
            (Gate::CYPow, [2, 0], vec![1e-20], [1, 10, 4, 10]),
        ] {
            let op = Operation::new(gate, wires.to_vec(), params);
            let sector = GateSectors::prepare(&c, &op).unwrap();
            assert_eq!(sector.rows_by_input[..4], expected);
        }
    }
}
