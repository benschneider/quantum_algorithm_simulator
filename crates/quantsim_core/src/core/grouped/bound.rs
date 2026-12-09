//! An upper bound on grouped storage from gate operands and definite input bits.
//! The estimator never allocates an amplitude vector or assumes a group will split.
use crate::core::{
    circuit::Circuit,
    types::{Gate, Operation, Param, QubitPrep},
};
use smallvec::SmallVec;
use std::collections::HashMap;

struct Node {
    root: usize,
    size: usize,
    // A known bit is always in a singleton factor.
    bit: Option<bool>,
}

#[derive(Default)]
struct Groups {
    // SWAP moves the labels, leaving the factors themselves intact.
    wires: HashMap<u32, usize>,
    nodes: Vec<Node>,
    largest_join: usize,
}

impl Groups {
    fn node(&mut self, wire: u32, circuit: &Circuit) -> usize {
        *self.wires.entry(wire).or_insert_with(|| {
            let id = self.nodes.len();
            let bit = match circuit.initial_preps.get(wire as usize).copied().flatten() {
                Some(QubitPrep::Plus | QubitPrep::Minus) => None,
                Some(QubitPrep::One) => Some(true),
                Some(QubitPrep::Zero) | None => Some(false),
            };
            self.nodes.push(Node {
                root: id,
                size: 1,
                bit,
            });
            id
        })
    }

    fn root(&mut self, mut i: usize) -> usize {
        while self.nodes[i].root != i {
            self.nodes[i].root = self.nodes[self.nodes[i].root].root;
            i = self.nodes[i].root;
        }
        i
    }

    fn join(&mut self, operands: &[usize]) {
        let Some((&first, rest)) = operands.split_first() else {
            return;
        };
        let mut root = self.root(first);
        self.nodes[first].bit = None;
        for &id in rest {
            self.nodes[id].bit = None;
            let mut other = self.root(id);
            if other == root {
                continue;
            }
            if self.nodes[root].size < self.nodes[other].size {
                std::mem::swap(&mut root, &mut other);
            }
            self.nodes[root].size += self.nodes[other].size;
            self.largest_join = self.largest_join.max(self.nodes[root].size);
            self.nodes[other].root = root;
        }
    }

    fn gate(&mut self, op: &Operation, circuit: &Circuit) {
        let ids: SmallVec<[usize; 3]> = op
            .qubits
            .iter()
            .map(|&wire| self.node(wire, circuit))
            .collect();
        let angle = op.params.first().map_or(0.0, |Param::Scalar(x)| *x);
        if let [a, b] = ids.as_slice() {
            if op.id == Gate::SWAP {
                self.wires.insert(op.qubits[0], *b);
                self.wires.insert(op.qubits[1], *a);
                return;
            }
        }
        if let [id] = ids.as_slice() {
            let bit = &mut self.nodes[*id].bit;
            match op.id {
                Gate::Z | Gate::SqrtZ | Gate::ZPow | Gate::Rz => {}
                Gate::X | Gate::Y => *bit = bit.map(|b| !b),
                Gate::Rx | Gate::Ry | Gate::XPow | Gate::YPow if angle == 0.0 => {}
                _ => *bit = None,
            }
            return;
        }

        if matches!(
            op.id,
            Gate::CZ | Gate::CCZ | Gate::CZPow | Gate::CCZPow | Gate::CRz
        ) {
            // The grouped executor drops inactive controls on an all-ones phase.
            if ids.iter().any(|&id| self.nodes[id].bit == Some(false))
                || matches!(op.id, Gate::CZPow | Gate::CCZPow) && angle % 2.0 == 0.0
                || op.id == Gate::CRz && angle == 0.0
            {
                return;
            }
            let active: SmallVec<[usize; 3]> = ids
                .into_iter()
                .filter(|&id| self.nodes[id].bit.is_none())
                .collect();
            self.join(&active);
        } else if let Some((_, _, action)) = op.controlled_action() {
            let (&target, controls) = ids.split_last().expect("controlled gate has a target");
            if controls.iter().any(|&id| self.nodes[id].bit == Some(false))
                || matches!(action, Gate::XPow | Gate::YPow) && angle % 2.0 == 0.0
            {
                return;
            }
            let mut active: SmallVec<[usize; 3]> = controls
                .iter()
                .copied()
                .filter(|&id| self.nodes[id].bit.is_none())
                .collect();
            if active.is_empty() && matches!(action, Gate::X | Gate::Y) {
                self.nodes[target].bit = self.nodes[target].bit.map(|b| !b);
            } else {
                active.push(target);
                self.join(&active);
            }
        } else {
            self.join(&ids);
        }
    }
}

/// Metadata-only proof that every operation preserves single-wire factors.
pub(in crate::core) fn certifies_product_operations(circuit: &Circuit, ops: &[&Operation]) -> bool {
    let mut groups = Groups::default();
    ops.iter().all(|op| {
        groups.gate(op, circuit);
        groups.largest_join < 2
    })
}

/// Stop as soon as a possible grouped factor reaches the candidate solver’s storage crossover.
/// The compact planner already validated the operations in this prefix.
pub(in crate::core) fn may_form_large_group(
    circuit: &Circuit,
    depth: usize,
    min_wires: u32,
) -> bool {
    let mut groups = Groups::default();
    circuit.steps.iter().take(depth).flatten().any(|op| {
        groups.gate(op, circuit);
        groups.largest_join >= min_wires as usize
    })
}

/// Estimate the cost of sweeping the participating grouped factors once per
/// gate. Use only on validated, arity-checked gates. The grouping bound can
/// overestimate work when the executor splits a factor or skips a control.
pub(in crate::core) fn estimated_factor_visits(circuit: &Circuit, depth: usize) -> f64 {
    let mut groups = Groups::default();
    let mut visits = 0.0;
    for op in circuit.steps.iter().take(depth).flatten() {
        groups.gate(op, circuit);
        if op.id != Gate::SWAP {
            let largest = op
                .qubits
                .iter()
                .map(|q| {
                    let root = groups.root(groups.wires[q]);
                    groups.nodes[root].size
                })
                .max()
                .unwrap_or(0);
            visits += 2.0_f64.powi(largest.min(128) as i32);
        }
    }
    visits
}

/// Upper bound on the number of complex amplitudes in grouped factors, starting
/// from the wire preparations. Stops at unsupported matrix definitions; intended
/// for estimating compact evolution buffers. Large estimates saturate at u64::MAX.
pub fn amplitude_bound(circuit: &Circuit) -> u64 {
    let mut groups = Groups::default();
    for op in circuit.steps.iter().flatten() {
        // Compact executors stop at an unsupported definition or malformed gate.
        if op.matrix.is_some()
            || op.id == Gate::Custom
            || op.qubits.iter().any(|&q| q as usize >= circuit.num_qubits)
            || !circuit
                .registry
                .get_meta(&op.id)
                .is_some_and(|m| m.arity.as_usize() == op.qubits.len())
        {
            break;
        }
        groups.gate(op, circuit);
    }
    let mut amplitudes = (circuit.num_qubits - groups.nodes.len()) as u128 * 2;
    for (i, node) in groups.nodes.iter().enumerate() {
        if i == node.root {
            if node.size >= u64::BITS as usize {
                return u64::MAX;
            }
            amplitudes += 1u128 << node.size;
        }
    }
    amplitudes.min(u64::MAX as u128) as u64
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn grouping_bound_covers_mixed_gates_and_permuted_controls_at_each_prefix() {
        for seed in 0..12 {
            let mut rng = StdRng::seed_from_u64(seed);
            let mut circuit = Circuit::new(8);
            circuit.initial_preps = (0..8)
                .map(|_| {
                    Some(
                        [
                            QubitPrep::Zero,
                            QubitPrep::One,
                            QubitPrep::Plus,
                            QubitPrep::Minus,
                        ][rng.gen_range(0..4)],
                    )
                })
                .collect();
            for _ in 0..32 {
                let (gate, arity, params) = match rng.gen_range(0..11) {
                    0 => (Gate::H, 1, vec![]),
                    1 => (Gate::X, 1, vec![]),
                    2 => (Gate::Ry, 1, vec![0.37]),
                    3 => (Gate::CX, 2, vec![]),
                    4 => (Gate::CRz, 2, vec![0.125]),
                    5 => (Gate::SWAP, 2, vec![]),
                    6 => (Gate::CCNOT, 3, vec![]),
                    7 => (Gate::CCZPow, 3, vec![-0.25]),
                    8 => (Gate::CXPow, 2, vec![2.0]),
                    9 => (Gate::CYPow, 2, vec![0.5]),
                    _ => (Gate::SYC, 2, vec![]),
                };
                circuit.steps.push(vec![Operation::new(
                    gate,
                    rand::seq::index::sample(&mut rng, 8, arity)
                        .iter()
                        .map(|q| q as u32)
                        .collect(),
                    params,
                )]);
                let depth = circuit.steps.len();
                let grouped = circuit.run_grouped_prefix(depth).unwrap();
                assert!(
                    amplitude_bound(&circuit) >= grouped.stored_amplitudes() as u64,
                    "seed {seed} at {depth}"
                );
                if grouped.largest_group_size() >= 2 {
                    assert!(
                        may_form_large_group(&circuit, depth, grouped.largest_group_size() as u32),
                        "seed {seed} at {depth}"
                    );
                }
            }
        }
    }
}
