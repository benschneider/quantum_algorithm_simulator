//! Generate narrow candidate layouts from two-wire interaction topology.
use super::{linear, Circuit, Operation};
use std::collections::{HashMap, HashSet, VecDeque};

type Graph = HashMap<u32, smallvec::SmallVec<[u32; 5]>>;

/// Degree-ordered breadth-first traversal (Cuthill–McKee). Wires touched only
/// by single-wire gates are absent and may be appended in any order. The
/// traversal proposes an order; each caller verifies every gate and cut.
pub(in crate::core) fn interaction_orders<'a>(
    ops: impl Iterator<Item = &'a Operation>,
) -> Option<impl Iterator<Item = Vec<u32>>> {
    let mut graph = Graph::new();
    for op in ops {
        match *op.qubits.as_slice() {
            [_] => continue,
            [a, b] if a != b => {
                for (q, other) in [(a, b), (b, a)] {
                    let neighbors = graph.entry(q).or_default();
                    if !neighbors.contains(&other) {
                        // A two-wire site has one partner and up to four wires
                        // in neighboring sites. No ordering can fit a sixth.
                        if neighbors.len() == 5 {
                            return None;
                        }
                        neighbors.push(other);
                    }
                }
            }
            _ => return None,
        }
    }
    if graph.is_empty() {
        return None;
    }
    Some(
        [false, true]
            .into_iter()
            .map(move |descending| traverse(&graph, descending)),
    )
}

fn traverse(graph: &Graph, descending: bool) -> Vec<u32> {
    let key = |q: &u32| (graph[q].len(), if descending { !q } else { *q });
    let mut seeds: Vec<_> = graph.keys().copied().collect();
    seeds.sort_unstable_by_key(key);
    let mut visited = HashSet::with_capacity(seeds.len());
    let mut queue = VecDeque::new();
    let mut order = Vec::with_capacity(seeds.len());
    for seed in seeds {
        if !visited.insert(seed) {
            continue;
        }
        queue.push_back(seed);
        while let Some(wire) = queue.pop_front() {
            order.push(wire);
            let mut next = graph[&wire].clone();
            next.sort_unstable_by_key(key);
            queue.extend(next.into_iter().filter(|&q| visited.insert(q)));
        }
    }
    order
}

/// Keep the established native-wire plan whenever available. A new layout
/// needs the existing static rank, storage and gate checks to pass.
pub(in crate::core) fn infer(
    circuit: &Circuit,
    depth: usize,
) -> Option<(linear::ExecutionBudget, Vec<usize>)> {
    let ops = || circuit.steps.iter().take(depth).flatten();
    let mut best = None;
    for active in interaction_orders(ops())? {
        let positions: HashMap<_, _> = active
            .iter()
            .enumerate()
            .map(|(i, &q)| (q, i as u32))
            .collect();
        let mut candidate = linear::LinearChain::new(circuit)?;
        if !ops().all(|op| candidate.accept_mapped(op, |q| positions[&q])) {
            continue;
        }
        let Some(
            budget @ linear::ExecutionBudget::Static {
                tensor_entries,
                max_bond,
            },
        ) = candidate.budget()
        else {
            continue;
        };
        let cost = (tensor_entries, max_bond);
        if best.as_ref().is_some_and(|(prior, _, _)| *prior <= cost) {
            continue;
        }
        let mut order: Vec<usize> = active.into_iter().map(|q| q as usize).collect();
        order.extend((0..circuit.num_qubits).filter(|&q| !positions.contains_key(&(q as u32))));
        best = Some((cost, budget, order));
    }
    best.map(|(_, budget, order)| (budget, order))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{
        compact::CompactState,
        types::{Gate, QubitPrep},
    };

    #[test]
    fn second_traversal_fits_an_edited_path_and_preserves_the_physical_operands() {
        let path = [12, 1, 8, 6, 11, 4, 7, 9, 5, 3, 10, 2, 0];
        let mut circuit = Circuit::new(path.len());
        circuit.initial_preps[12] = Some(QubitPrep::Minus);
        circuit.initial_preps[6] = Some(QubitPrep::One);
        for &q in &path {
            circuit.steps.push(vec![Operation::new(
                Gate::Ry,
                vec![q],
                vec![0.21 + 0.017 * q as f32],
            )]);
        }
        for edge in path.windows(2) {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CY, edge.to_vec(), vec![])]);
        }
        for edge in [[2, 5], [7, 5]] {
            circuit.steps.push(vec![Operation::new(
                Gate::CXPow,
                edge.to_vec(),
                vec![-0.41],
            )]);
        }

        let span = |order: Vec<u32>| {
            let pos: HashMap<_, _> = order
                .into_iter()
                .enumerate()
                .map(|(i, q)| (q, i / 2))
                .collect();
            circuit
                .steps
                .iter()
                .flatten()
                .filter_map(|op| match *op.qubits.as_slice() {
                    [a, b] => Some(pos[&a].abs_diff(pos[&b])),
                    _ => None,
                })
                .max()
                .unwrap()
        };
        let spans: Vec<_> = interaction_orders(circuit.steps.iter().flatten())
            .unwrap()
            .map(span)
            .collect();
        assert_eq!(spans, [2, 1]);
        let depth = circuit.steps.len();
        let CompactState::PairedSite(actual) = circuit.run_compact_prefix(depth).unwrap() else {
            panic!("the second candidate should route the edited path")
        };
        let expected = circuit.run_grouped_prefix(depth).unwrap();
        for x in 0u32..1 << path.len() {
            let x = x.into();
            assert!(
                (actual.amplitude_wide(&x).unwrap() - expected.amplitude_wide(&x).unwrap()).norm()
                    < 2e-7
            );
        }
    }
}
