//! Compact a connected diagonal phase section after product preparation.
use super::independent::Independent;
use super::independent_cdf::IndependentCdf;
use super::leaf_product::Leaves;
use super::phase::{FlatPhase, Terminal};
use super::phase_layer::{Layer, STAR_TARGETS};
use super::{Circuit, Factor, FactorState, Gate, GroupedState, SmallVec};
use crate::core::circuit::phase::{controlled_quarters, QuadraticPhase};
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub(super) struct PhaseFactor {
    pub(super) wires: Vec<u32>,
    pub(super) state: FlatPhase,
}

// A 17-wire dense factor occupies 2 MiB.
const MIN_WIRES: usize = 17;
// Largest active factor completed by the legacy grouped 5 GB benchmark.
// Preserve its component rounding there, and its one-H sampling route.
pub(in crate::core) const DENSE_COMPAT_MAX_WIRES: usize = 27;

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while i != parent[i] {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

impl Circuit {
    pub(in crate::core) fn grouped_phase_prefix(
        &self,
        depth: usize,
        first: usize,
    ) -> Option<GroupedState> {
        let prefix = &self.steps[..depth.min(self.steps.len())];
        let mut ops = prefix.get(first..)?.iter().flatten().peekable();
        let n = self.num_qubits;
        if n < MIN_WIRES
            || controlled_quarters(ops.peek()?).is_none()
            || ops.clone().nth(MIN_WIRES - 2).is_none()
        {
            return None;
        }
        if prefix[..first]
            .iter()
            .flatten()
            .any(|op| op.qubits.len() != 1)
        {
            return None;
        }

        // A dense join concatenates newer factors before older ones, then
        // appends the result as the newest factor. Record this tree once to
        // recover both its exact bit order and its floating-point product.
        let mut parent: Vec<_> = (0..n).collect();
        let mut joins = Vec::new();
        let mut degree = vec![0usize; n];
        let mut weights = HashMap::new();
        while let Some(op) = ops.next_if(|op| op.id != Gate::H) {
            let turn = controlled_quarters(op)?;
            let &[a, b] = op.qubits.as_slice() else {
                return None;
            };
            let (a, b) = (a.min(b) as usize, a.max(b) as usize);
            let weight = weights.entry((a, b)).or_insert(0);
            if *weight == 0 {
                degree[a] += 1;
                degree[b] += 1;
            }
            *weight = (*weight + turn).rem_euclid(4);
            if *weight == 0 {
                degree[a] -= 1;
                degree[b] -= 1;
                // Grouped execution can detach a singleton here. Fall back
                // to preserve its factor order and therefore its seeded shots.
                if degree[a] == 0 || degree[b] == 0 {
                    return None;
                }
            }
            let x = root(&mut parent, a);
            let y = root(&mut parent, b);
            if x != y {
                let next = parent.len();
                parent[x] = next;
                parent[y] = next;
                joins.push((x.max(y), x.min(y)));
                parent.push(next);
            }
        }

        // A single connected active component leaves only singleton spectators.
        // For k participating wires its join tree contains k-1 internal nodes.
        let width = joins.len() + 1;
        if width < MIN_WIRES || (n..parent.len() - 1).any(|i| parent[i] == i) {
            return None;
        }
        let mut prepared = self.execute_product_prefix(first, true).ok()?;
        let mut final_h = Vec::new();
        let mut targeted = vec![false; n];
        for op in ops {
            let &[wire] = op.qubits.as_slice() else {
                return None;
            };
            if op.id != Gate::H || !op.params.is_empty() {
                return None;
            }
            // An untouched leaf is its own root. Its H acts entirely on the
            // product factor, independently of the phase graph.
            if parent[wire as usize] == wire as usize {
                prepared.wires[wire as usize]
                    .apply_single(op, &self.registry, 0.0)
                    .ok()?;
            } else {
                if std::mem::replace(&mut targeted[wire as usize], true) {
                    return None;
                }
                final_h.push(wire);
            }
        }
        if final_h.len() == 1 && width <= DENSE_COMPAT_MAX_WIRES {
            return None;
        }
        let mut magnitudes: Vec<_> = prepared.wires.iter().map(|w| w.amplitudes[0].re).collect();
        for &(high, low) in &joins {
            magnitudes.push(magnitudes[high] * magnitudes[low]);
        }
        let magnitude = *magnitudes.last()?;
        let mut wires = Vec::with_capacity(width);
        let mut linear = Vec::with_capacity(width);
        let mut local = vec![None; n];
        let mut stack = vec![parent.len() - 1];
        while let Some(i) = stack.pop() {
            if i >= n {
                let (high, low) = joins[i - n];
                stack.extend([low, high]);
            } else {
                let wire = &prepared.wires[i];
                let zero = wire.amplitudes[0];
                if zero.im != 0.0 || zero.re <= 0.0 {
                    return None;
                }
                local[i] = Some(wires.len() as u32);
                wires.push(i as u32);
                linear.push(if wire.x_minus()? { 4 } else { 0 });
            }
        }
        let h: Vec<_> = final_h
            .into_iter()
            .map(|wire| local[wire as usize])
            .collect::<Option<_>>()?;
        let pairs = weights
            .into_iter()
            .filter(|(_, w)| *w != 0)
            .map(|((a, b), w)| (local[a].unwrap(), local[b].unwrap(), w))
            .collect();
        let form = QuadraticPhase::new(linear, pairs);
        let terminal = match h.len() {
            0 => Terminal::None,
            k if k >= STAR_TARGETS && form.star_hub().is_none() => {
                let tree = Independent::new(&form, width, h)?;
                let ordered = if width <= f64::MANTISSA_DIGITS as usize {
                    Some(Box::new(IndependentCdf::new(
                        &form,
                        width,
                        tree.targets(),
                        magnitude,
                    )?))
                } else {
                    None
                };
                Terminal::Independent(Box::new(tree), ordered)
            }
            STAR_TARGETS => Terminal::Layer(Box::new(Layer::split_star(&form, h)?)),
            k if k > STAR_TARGETS => Terminal::Leaves(Box::new(Leaves::new(&form, width, h)?)),
            _ => Terminal::Layer(Box::new(Layer::new(&form, h))),
        };
        let spectator_count = n - width;
        let mut factors = Vec::with_capacity(spectator_count);
        let mut wire_locations = Vec::with_capacity(n);
        for (q, (wire, bit)) in prepared.wires.into_iter().zip(local).enumerate() {
            let location = if let Some(i) = bit {
                spectator_count + i as usize
            } else {
                let slot = factors.len();
                factors.push(Factor {
                    order: q,
                    wires: SmallVec::from_buf([q as u32]),
                    state: FactorState::Single(wire),
                });
                slot
            };
            wire_locations.push(location as u32);
        }

        Some(GroupedState {
            num_qubits: n,
            factors,
            wire_locations,
            next_order: n,
            #[cfg(not(target_arch = "wasm32"))]
            widest_split: 0,
            // This representation has no dense factors. Its terminal phase
            // component is readout-only; every spectator stays inline.
            dense_budget: None,
            sampling_checkpoints: Default::default(),
            phase: Some(Box::new(PhaseFactor {
                wires,
                state: FlatPhase::new(form, width, magnitude, terminal),
            })),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::types::{Operation, QubitPrep};

    #[test]
    fn interacting_terminal_targets_decline_the_wide_phase_prefix() {
        let mut c = Circuit::new(60);
        c.initial_preps.fill(Some(QubitPrep::Plus));
        let edge = |a, b| vec![Operation::new(Gate::CZPow, vec![a, b], vec![0.5])];
        for q in 1..60 {
            c.steps.push(edge((q - 1) / 2, q));
        }
        let targets = [1, 2, 7, 8, 9, 10, 11];
        c.steps.push(
            targets
                .map(|q| Operation::new(Gate::H, vec![q], vec![]))
                .to_vec(),
        );
        assert!(c.grouped_phase_prefix(c.steps.len(), 0).is_some());
        c.steps.insert(c.steps.len() - 1, edge(1, 7));
        // Check recognition directly: replaying the rejected 60-wire circuit
        // through a dense fallback would require an exponential allocation.
        assert!(c.grouped_phase_prefix(c.steps.len(), 0).is_none());
    }
}
