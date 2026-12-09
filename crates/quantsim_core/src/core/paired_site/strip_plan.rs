//! Search candidate strip boundaries and certify replay from a product input.
use super::Circuit;
use crate::core::{mps_bound::log2_gate_rank, types::Gate};
use nalgebra::DMatrix;
use std::collections::{BTreeMap, VecDeque};

const MAX_WIRES: usize = 64;
const MAX_SITE: usize = 8;
const MAX_RANK_LOG2: usize = 5;
const MAX_GATES: usize = 4096;
const MAX_WORKSPACE_BYTES: u64 = 128 << 20;

#[derive(Debug)]
pub(in crate::core) struct StripPlan {
    pub(super) groups: Vec<Vec<usize>>,
    pub(super) ranks: Vec<usize>,
    pub(in crate::core) workspace_bytes: u64,
    pub(in crate::core) output_entries: u64,
    pub(in crate::core) max_output_bond: usize,
}

#[derive(Default, Clone, Copy)]
struct Edge {
    gates: usize,
    growth: usize,
}

struct Graph {
    neighbors: Vec<u64>,
    edges: Vec<Vec<Edge>>,
    touches: Vec<usize>,
}

fn wires(mut set: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if set == 0 {
            return None;
        }
        let wire = set.trailing_zeros() as usize;
        set &= set - 1;
        Some(wire)
    })
}

impl Graph {
    fn new(circuit: &Circuit, depth: usize) -> Option<Self> {
        let n = circuit.num_qubits;
        let mut graph = Self {
            neighbors: vec![0; n],
            edges: vec![vec![Edge::default(); n]; n],
            touches: vec![0; n],
        };
        for (i, op) in circuit.steps.iter().take(depth).flatten().enumerate() {
            if i >= MAX_GATES || op.id == Gate::Custom || op.matrix.is_some() {
                return None;
            }
            let meta = circuit.registry.get_meta(&op.id)?;
            if op.qubits.len() != meta.arity.as_usize()
                || !matches!(op.qubits.len(), 1 | 2)
                || op.params.len() != meta.parameter_labels().len()
                || op
                    .params
                    .iter()
                    .any(|crate::core::types::Param::Scalar(p)| !p.is_finite())
            {
                return None;
            }
            for &q in &op.qubits {
                *graph.touches.get_mut(q as usize)? += 1;
            }
            if let &[a, b] = op.qubits.as_slice() {
                let (a, b) = (a as usize, b as usize);
                if a == b {
                    return None;
                }
                let growth = log2_gate_rank(op);
                for (i, j) in [(a, b), (b, a)] {
                    graph.neighbors[i] |= 1 << j;
                    graph.edges[i][j].gates += 1;
                    graph.edges[i][j].growth += growth;
                }
            }
        }
        Some(graph)
    }

    fn distances(&self, seed: usize) -> Vec<usize> {
        let mut d = vec![usize::MAX; self.neighbors.len()];
        let mut queue = VecDeque::from([seed]);
        d[seed] = 0;
        while let Some(i) = queue.pop_front() {
            for j in wires(self.neighbors[i]) {
                if d[j] == usize::MAX {
                    d[j] = d[i] + 1;
                    queue.push_back(j);
                }
            }
        }
        d
    }

    fn candidate_orders(&self) -> Vec<Vec<usize>> {
        let n = self.neighbors.len();
        let mut unvisited = u64::MAX >> (64 - n);
        let mut orders = Vec::new();
        // Components may be concatenated freely. Axes inside each component
        // come from its weighted Laplacian and distances from candidate roots.
        while let Some(seed) = wires(unvisited).next() {
            let d = self.distances(seed);
            let component: Vec<_> = wires(unvisited).filter(|&i| d[i] != usize::MAX).collect();
            for &i in &component {
                unvisited &= !(1 << i);
            }
            let size = component.len();
            let mut choices = vec![component.clone()];
            if size > 1 {
                let mut lap = DMatrix::<f64>::zeros(size, size);
                for (i, &a) in component.iter().enumerate() {
                    for (j, &b) in component.iter().enumerate().take(i) {
                        let e = self.edges[a][b];
                        let w = e.gates.max(e.growth) as f64;
                        lap[(i, i)] += w;
                        lap[(j, j)] += w;
                        lap[(i, j)] = -w;
                        lap[(j, i)] = -w;
                    }
                }
                let eig = lap.symmetric_eigen();
                let mut modes: Vec<_> = (0..size).collect();
                modes.sort_by(|&i, &j| eig.eigenvalues[i].total_cmp(&eig.eigenvalues[j]));
                let by_mode = |i: usize, j: usize, m: usize| {
                    eig.eigenvectors[(i, m)]
                        .total_cmp(&eig.eigenvectors[(j, m)])
                        .then(i.cmp(&j))
                };
                for &m in modes.iter().skip(1).take(4) {
                    let mut indices: Vec<_> = (0..size).collect();
                    indices.sort_unstable_by(|&i, &j| by_mode(i, j, m));
                    choices.push(indices.iter().map(|&i| component[i]).collect());
                }
                for &root in &component {
                    let d = self.distances(root);
                    let mut indices: Vec<_> = (0..size).collect();
                    indices.sort_unstable_by(|&i, &j| {
                        d[component[i]]
                            .cmp(&d[component[j]])
                            .then_with(|| by_mode(i, j, modes[1]))
                    });
                    choices.push(indices.iter().map(|&i| component[i]).collect());
                }
            }
            orders.push(choices);
        }
        let count = orders.iter().map(Vec::len).max().unwrap_or(0);
        (0..count)
            .map(|i| {
                orders
                    .iter()
                    .flat_map(|c| c[i % c.len()].iter().copied())
                    .collect()
            })
            .collect()
    }

    fn cuts(&self) -> Vec<Vec<Cut>> {
        let n = self.neighbors.len();
        let mut cuts = BTreeMap::new();
        cuts.insert(
            0,
            Cut {
                mask: 0,
                with_neighbors: 0,
                rank: 1,
                crossing: 0,
            },
        );
        for order in self.candidate_orders() {
            let (mut mask, mut neighbors, mut growth, mut crossing) = (0u64, 0u64, 0usize, 0usize);
            for (i, wire) in order.into_iter().enumerate() {
                for j in wires(self.neighbors[wire]) {
                    let e = self.edges[wire][j];
                    if mask & (1 << j) != 0 {
                        growth -= e.growth;
                        crossing -= e.gates;
                    } else {
                        growth += e.growth;
                        crossing += e.gates;
                    }
                }
                mask |= 1 << wire;
                neighbors |= self.neighbors[wire];
                // The product of every crossing operator rank bounds every
                // prefix; the dimensions of both Hilbert spaces also bound it.
                let exponent = growth.min(i + 1).min(n - i - 1);
                if exponent <= MAX_RANK_LOG2 {
                    cuts.entry(mask).or_insert(Cut {
                        mask,
                        with_neighbors: mask | neighbors,
                        rank: 1 << exponent,
                        crossing: crossing as u64,
                    });
                }
            }
        }
        let mut by_size = vec![vec![]; n + 1];
        for (_, cut) in cuts {
            by_size[cut.mask.count_ones() as usize].push(cut);
        }
        by_size
    }
}

#[derive(Clone, Copy)]
struct Cut {
    mask: u64,
    with_neighbors: u64,
    rank: u64,
    crossing: u64,
}

impl StripPlan {
    pub(in crate::core) fn infer(circuit: &Circuit, depth: usize) -> Option<Self> {
        let n = circuit.num_qubits;
        if !(16..=MAX_WIRES).contains(&n) || circuit.initial_state.is_some() {
            return None;
        }
        let graph = Graph::new(circuit, depth)?;
        let cuts = graph.cuts();
        let mut paths = BTreeMap::new();
        paths.insert(0u64, (0u64, 0u64, 0u64));
        for b in cuts.iter().skip(1).flatten() {
            let size = b.mask.count_ones() as usize;
            let mut best = None;
            for group in &cuts[size.saturating_sub(MAX_SITE)..size] {
                for a in group {
                    // All neighbors of the older prefix must lie in the new
                    // prefix, so no gate can jump over an intermediate site.
                    if a.with_neighbors & !b.mask != 0 {
                        continue;
                    }
                    let Some(&(work, payload, _)) = paths.get(&a.mask) else {
                        continue;
                    };
                    let site = b.mask ^ a.mask;
                    let entries = a.rank * (1 << site.count_ones()) * b.rank;
                    let touches = wires(site).map(|q| graph.touches[q] as u64).sum::<u64>();
                    let qr = entries * (a.crossing * a.rank + b.crossing * b.rank);
                    let cost = entries * (1 + touches) + 2 * qr + b.crossing * (4 * b.rank).pow(3);
                    let next = (work + cost, payload + entries, a.mask);
                    if best.is_none_or(|old| next < old) {
                        best = Some(next);
                    }
                }
            }
            if let Some(label) = best {
                paths.insert(b.mask, label);
            }
        }
        let full = u64::MAX >> (64 - n);
        let tensor_entries = paths.get(&full)?.1;
        let mut mask = full;
        let mut groups = vec![];
        let mut ranks = vec![];
        while mask != 0 {
            let previous = paths[&mask].2;
            groups.push(wires(mask ^ previous).collect::<Vec<_>>());
            if previous != 0 {
                ranks.push(
                    cuts[previous.count_ones() as usize]
                        .iter()
                        .find(|c| c.mask == previous)?
                        .rank as usize,
                );
            }
            mask = previous;
        }
        groups.reverse();
        ranks.reverse();
        let widths: Vec<_> = groups.iter().map(Vec::len).collect();
        let largest_site = widths
            .iter()
            .enumerate()
            .map(|(i, &d)| {
                let left = if i == 0 { 1 } else { ranks[i - 1] };
                let right = ranks.get(i).copied().unwrap_or(1);
                (left * right * (1usize << d)) as u64
            })
            .max()?;
        let replay_bytes =
            16 * (tensor_entries + 4 * largest_site) + 1024 * groups.len() as u64 + 8192;
        let (repack_bytes, output_entries, max_output_bond) =
            super::strip_output::repack_bounds(&widths, &ranks)?;
        let workspace_bytes = replay_bytes.max(repack_bytes);
        if workspace_bytes > MAX_WORKSPACE_BYTES {
            return None;
        }
        Some(Self {
            groups,
            ranks,
            workspace_bytes,
            output_entries,
            max_output_bond,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::types::{Gate, Operation};

    fn grid(edit: &str, shuffled: bool) -> Circuit {
        let mut c = Circuit::new(40);
        let wire = |i: usize| {
            if shuffled {
                ((i * 13 + 7) % 40) as u32
            } else {
                i as u32
            }
        };
        c.steps.push(
            (0..40)
                .map(|i| Operation::new(Gate::H, vec![wire(i)], vec![]))
                .collect(),
        );
        for i in 0..40 {
            if i % 8 != 7 {
                let gate = if edit == "far-mix" && i == 18 {
                    Operation::new(Gate::FSim, vec![wire(3), wire(19)], vec![0.31, -0.47])
                } else if edit == "mix" && i == 19 {
                    Operation::new(Gate::FSim, vec![wire(i), wire(i + 1)], vec![0.29, 0.12])
                } else {
                    Operation::new(Gate::CZ, vec![wire(i), wire(i + 1)], vec![])
                };
                c.steps.push(vec![gate]);
            }
            if i < 32
                && (0..if edit == "far-mix" { 5 } else { 3 }).any(|j| (3 * j + i / 8) % 8 == i % 8)
            {
                c.steps.push(vec![Operation::new(
                    Gate::CZ,
                    vec![wire(i), wire(i + 8)],
                    vec![],
                )]);
            }
        }
        if edit == "chord" {
            c.steps.push(vec![Operation::new(
                Gate::CZ,
                vec![wire(0), wire(39)],
                vec![],
            )]);
        }
        c
    }
    #[test]
    fn edited_layouts_certify_every_crossing_and_prefix() {
        for edit in ["base", "mix", "chord", "far-mix"] {
            for shuffled in [false, true] {
                let c = grid(edit, shuffled);
                let plan = StripPlan::infer(&c, c.steps.len()).expect("grid admits strip replay");
                let mut site = [usize::MAX; 40];
                for (i, g) in plan.groups.iter().enumerate() {
                    for &q in g {
                        assert_eq!(site[q], usize::MAX);
                        site[q] = i;
                    }
                }
                assert!(site.iter().all(|&i| i < plan.groups.len()));
                for (j, &bound) in plan.ranks.iter().enumerate() {
                    let left = site.iter().filter(|&&i| i <= j).count();
                    let mut crossing_growth = 0;
                    for op in c.steps.iter().flatten() {
                        if let &[a, b] = op.qubits.as_slice() {
                            let (a, b) = (site[a as usize], site[b as usize]);
                            assert!(a.abs_diff(b) <= 1);
                            if (a <= j) != (b <= j) {
                                crossing_growth += log2_gate_rank(op);
                            }
                        }
                        assert!((1usize << crossing_growth.min(left).min(40 - left)) <= bound);
                    }
                    assert!(bound <= 32);
                }
            }
        }
    }
    #[test]
    fn automatic_replay_checks_the_callers_workspace_before_evolving() {
        use crate::core::compact::CompactState;

        let c = grid("far-mix", true);
        let depth = c.steps.len();
        let plan = c.plan_compact_prefix(depth).unwrap();
        let bytes = plan
            .strip_replay_workspace_bytes()
            .expect("certified strips");
        assert!(c
            .run_compact_prefix_with_budget(depth, Some(bytes - 1))
            .is_err());
        let CompactState::PairedSite(state) = plan.execute_with_budget(Some(bytes)).unwrap() else {
            panic!("expected the planned strip replay");
        };
        // Equal superposition followed by CZ and a number-preserving fSim:
        // the amplitude at zero is unchanged by every entangling gate.
        let zero = state.amplitude_wide(&crate::BasisIndex::ZERO).unwrap();
        assert!((zero * 2f64.powi(20) - 1.0).norm() < 1e-7);
    }

    #[test]
    fn unrepresentable_dense_interaction_graph_declines() {
        let mut c = Circuit::new(30);
        for a in 0..30 {
            for b in 0..a {
                c.steps
                    .push(vec![Operation::new(Gate::CZ, vec![a, b], vec![])]);
            }
        }
        assert!(StripPlan::infer(&c, c.steps.len()).is_none());
    }
}
