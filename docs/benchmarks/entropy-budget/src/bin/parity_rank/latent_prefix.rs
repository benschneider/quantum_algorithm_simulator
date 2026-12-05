//! Bound the cost of inverse-CDF sampling in physical (grouped) address order.
//! A trellis cut keeps just the parity syndromes reachable from both sides.
use super::{latent::Index, order, Op};
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::collections::HashMap;

// Across all prefixes, bound successful edges and attempted edge inspections.
const MAX_EDGES: usize = 1 << 16;
const MAX_ATTEMPTS: usize = 1 << 19;

#[derive(Clone, Default)]
struct Span {
    rows: [u64; 32],
    inputs: [u64; 32],
}

impl Span {
    fn insert(&mut self, mut x: u64, mut inputs: u64) {
        while x != 0 {
            let p = x.ilog2() as usize;
            if self.rows[p] == 0 {
                self.rows[p] = x;
                self.inputs[p] = inputs;
                return;
            }
            x ^= self.rows[p];
            inputs ^= self.inputs[p];
        }
    }

    fn solve(&self, mut x: u64) -> Option<u64> {
        let mut inputs = 0;
        while x != 0 {
            let p = x.ilog2() as usize;
            if self.rows[p] == 0 {
                return None;
            }
            x ^= self.rows[p];
            inputs ^= self.inputs[p];
        }
        Some(inputs)
    }
}

struct Edge {
    from: usize,
    to: usize,
    local: usize,
}
struct Step {
    edges: Vec<Edge>,
    destinations: usize,
}
struct Prefix {
    mask: u64,
    span: Span,
    steps: Vec<Step>,
}

struct Weights {
    values: Vec<u64>,
    shift: usize,
}

impl Prefix {
    fn build(
        mask: u64,
        index: &Index,
        weights: &[Weights],
        edges_left: &mut usize,
        attempts_left: &mut usize,
        scratch_len: &mut usize,
    ) -> Option<Self> {
        // For the homogeneous problem retain a state only when future blocks
        // can cancel it. Translating by any solution handles an arbitrary prefix.
        let mut suffix = vec![Span::default(); index.blocks.len() + 1];
        for b in (0..index.blocks.len()).rev() {
            suffix[b] = suffix[b + 1].clone();
            for (i, &physical) in index.blocks[b].masks.iter().enumerate() {
                suffix[b].insert(physical & mask, 1 << (weights[b].shift + i));
            }
        }
        let mut states = vec![0u64];
        let mut steps = Vec::new();
        for (b, block) in index.blocks.iter().enumerate() {
            *attempts_left =
                attempts_left.checked_sub(states.len().checked_mul(block.coefficients.len())?)?;
            let deltas: Vec<_> = (0..block.coefficients.len())
                .map(|i| block.physical(i as u64) & mask)
                .collect();
            let mut slots = HashMap::new();
            let mut next = Vec::new();
            let mut edges = Vec::new();
            for (from, &state) in states.iter().enumerate() {
                for (local, &delta) in deltas.iter().enumerate() {
                    let target = state ^ delta;
                    if suffix[b + 1].solve(target).is_none() {
                        continue;
                    }
                    *edges_left = edges_left.checked_sub(1)?;
                    let to = *slots.entry(target).or_insert_with(|| {
                        let slot = next.len();
                        next.push(target);
                        slot
                    });
                    edges.push(Edge { from, to, local });
                }
            }
            *scratch_len = (*scratch_len).max(next.len());
            steps.push(Step {
                edges,
                destinations: next.len(),
            });
            states = next;
        }
        debug_assert_eq!(states, [0]);
        Some(Self {
            mask,
            span: suffix.remove(0),
            steps,
        })
    }

    fn mass<'a>(
        &self,
        physical: u64,
        weights: &[Weights],
        mut current: &'a mut [u64],
        mut next: &'a mut [u64],
    ) -> u64 {
        let Some(solution) = self.span.solve(physical & self.mask) else {
            return 0;
        };
        current[0] = 1;
        for (step, weights) in self.steps.iter().zip(weights) {
            let local_offset = ((solution >> weights.shift) as usize) & (weights.values.len() - 1);
            next[..step.destinations].fill(0);
            for e in &step.edges {
                next[e.to] += current[e.from] * weights.values[e.local ^ local_offset];
            }
            (current, next) = (next, current);
        }
        current[0]
    }
}

pub struct Plan {
    levels: Vec<(u64, Prefix)>,
    weights: Vec<Weights>,
    offset: u64,
    total: u64,
    edges: usize,
    scratch_len: usize,
}

impl Plan {
    pub fn new(n: usize, ops: &[Op], index: &Index) -> Option<Self> {
        // Same grouped-width guard as the baseline order predictor, including
        // room for split buffers. Squared integer weights fit exactly in f64.
        if n > 22 || !ops.iter().any(|op| matches!(op, Op::Ccz(..))) {
            return None;
        }
        let groups = order::bounded_factor_order(n, ops)?;
        let [wires] = groups.as_slice() else {
            return None;
        };
        if wires.len() != n {
            return None;
        }
        let mut rank = 0usize;
        let mut weights = Vec::new();
        for block in &index.blocks {
            let shift = rank;
            rank += block.masks.len();
            if rank > 22 {
                return None;
            }
            weights.push(Weights {
                shift,
                values: block.coefficients.iter().map(|&a| (a * a) as u64).collect(),
            });
        }
        let mut mask = 0;
        let mut levels = Vec::new();
        let mut edges_left = MAX_EDGES;
        let mut attempts_left = MAX_ATTEMPTS;
        let mut scratch_len = 1;
        for &wire in wires.iter().rev() {
            let bit = 1u64 << wire;
            mask |= bit;
            levels.push((
                bit,
                Prefix::build(
                    mask,
                    index,
                    &weights,
                    &mut edges_left,
                    &mut attempts_left,
                    &mut scratch_len,
                )?,
            ));
        }
        Some(Self {
            levels,
            weights,
            offset: index.offset,
            total: 1u64 << (2 * rank),
            edges: MAX_EDGES - edges_left,
            scratch_len,
        })
    }

    pub fn edges(&self) -> usize {
        self.edges
    }

    fn address(&self, mut draw: u64, left: &mut [u64], right: &mut [u64]) -> u64 {
        let mut address = 0;
        for (bit, level) in &self.levels {
            let zero = level.mass(address ^ self.offset, &self.weights, left, right);
            if draw >= zero {
                draw -= zero;
                address |= bit;
            }
        }
        address
    }

    pub fn sample(&self, shots: usize, seed: u64) -> Vec<u64> {
        let mut rng = StdRng::seed_from_u64(seed);
        let mut left = vec![0; self.scratch_len];
        let mut right = vec![0; self.scratch_len];
        (0..shots)
            .map(|_| {
                let draw = (rng.gen::<f64>() * self.total as f64) as u64;
                self.address(draw, &mut left, &mut right)
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{automatic, latent};
    fn circuit(n: usize) -> Vec<Op> {
        let mut ops: Vec<_> = (0..n).map(Op::H).collect();
        for q in (0..n).step_by(3) {
            ops.push(Op::Ccz(q, q + 1, q + 2));
        }
        ops.extend((0..n - 1).map(|q| Op::Cx(q, q + 1)));
        ops.push(Op::Z(2));
        ops.extend((0..n).map(Op::H));
        ops
    }

    #[test]
    fn prefix_decisions_match_every_integer_draw_in_physical_order() {
        let ops = circuit(6);
        let index = latent::compile(6, &ops, 16).unwrap();
        let plan = Plan::new(6, &ops, &index).unwrap();
        let groups = order::bounded_factor_order(6, &ops).unwrap();
        let mut left = vec![0; plan.scratch_len];
        let mut right = vec![0; plan.scratch_len];
        let mut draw = 0;
        for local in 0..64u64 {
            let physical = groups[0]
                .iter()
                .enumerate()
                .fold(0, |v, (i, q)| v | (((local >> i) & 1) << q));
            let numerator = (64. * index.amplitude(physical)) as i64;
            for _ in 0..numerator * numerator {
                assert_eq!(plan.address(draw, &mut left, &mut right), physical);
                draw += 1;
            }
        }
        assert_eq!(draw, plan.total);
    }

    #[test]
    fn declines_before_exceeding_work_or_transition_budget() {
        let index = latent::compile(6, &circuit(6), 3).unwrap();
        let weights = vec![
            Weights {
                values: vec![0; 8],
                shift: 0,
            },
            Weights {
                values: vec![0; 8],
                shift: 3,
            },
        ];
        for (mut edges_left, mut attempts_left) in [(1, 100), (100, 1)] {
            let mut scratch = 1;
            assert!(Prefix::build(
                1,
                &index,
                &weights,
                &mut edges_left,
                &mut attempts_left,
                &mut scratch
            )
            .is_none());
        }
    }

    #[test]
    fn native_draws_above_joint_support_cap() {
        let ops = circuit(18);
        let idx = latent::compile(18, &ops, 3).unwrap();
        let plan = Plan::new(18, &ops, &idx).unwrap();
        let c = automatic::author(18, &ops);
        let state = c.run_grouped_prefix(c.steps.len()).unwrap();
        for seed in [42, 913] {
            let shots = state.sample(96, seed);
            assert!(plan.sample(96, seed).into_iter().map(u128::from).eq(shots));
        }
        assert!(plan.edges() < 1 << 18);
        assert!(plan.sample(0, 0).is_empty());
    }
}
