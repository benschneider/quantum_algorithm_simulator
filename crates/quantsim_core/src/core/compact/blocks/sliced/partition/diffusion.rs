//! Test a graph-derived ordering for the initial balanced partition.
//! The production cut scoring, vertex moves and tensor pricing are shared.
use super::*;

/// Smooth traversal ranks over internal edges of the current subgraph.
/// A uniform step preserves constants and accounts for parallel edges.
pub(super) fn reorder(neighbors: &[Vec<usize>], side: &[u8], order: &mut [usize]) {
    let degree = order.iter().map(|&v| neighbors[v].len()).max().unwrap_or(0);
    if degree == 0 {
        return;
    }
    let step = 0.5 / degree as f64;
    let mut value = vec![0.; neighbors.len()];
    let mut next = value.clone();
    for (rank, &v) in order.iter().enumerate() {
        value[v] = rank as f64;
    }
    for _ in 0..32 {
        for &v in order.iter() {
            let delta: f64 = neighbors[v]
                .iter()
                .copied()
                .filter(|&w| side[w] != 2)
                .map(|w| value[w] - value[v])
                .sum();
            next[v] = value[v] + step * delta;
        }
        std::mem::swap(&mut next, &mut value);
    }
    order.sort_by(|&a, &b| value[a].total_cmp(&value[b]));
}

#[test]
#[ignore = "compare native partition starts at the same workspace and trial count"]
fn diffusion_partition_sweep() {
    use super::super::tests::{folded_zero_output, tree_macs};
    use std::time::Instant;
    let circuit = crate::circuits::load_template("sycamore_sampling_53").unwrap();
    for (depth, edited) in [
        (36, false),
        (40, false),
        (44, false),
        (45, false),
        (45, true),
        (49, false),
        (53, false),
    ] {
        let mut c = circuit.clone();
        if edited {
            // Remove a coupler in the last two-wire layer of the prefix.
            let col = c.steps[..depth]
                .iter_mut()
                .rev()
                .find(|s| s.iter().any(|op| op.qubits.len() == 2))
                .unwrap();
            let j = col.iter().position(|op| op.qubits.len() == 2).unwrap();
            col.remove(j);
        }
        let (leaves, factor) = folded_zero_output(&c, depth);
        let axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
        let vertices: Vec<_> = (0..leaves.len()).collect();
        let mut graph = Graph::new(&leaves);
        let cap = 20e9;
        let workspace = 64 << 20;
        let charge = 250. * (leaves.len() as f64).powi(2);
        let trials = ((0.04 * cap / charge) as usize).min(48);
        let budget = cap - trials as f64 * charge;
        for diffuse in [false, true] {
            graph.diffuse_order = diffuse;
            let mut rng = StdRng::seed_from_u64(42);
            let start = Instant::now();
            let mut lower = u128::MAX;
            let mut count = 0;
            let mut best: Option<Plan> = None;
            for _ in 0..trials {
                let mut path = Vec::new();
                graph.tree(&vertices, &mut path, &mut rng);
                let path = refine(axes.clone(), &path);
                lower = lower.min(tree_macs(&leaves, path.iter().copied()).into_iter().sum());
                // Ignore the work cap only while pricing. Do not contract a declined tree.
                if let Some(p) = price(
                    &leaves,
                    &path,
                    graph.edge_count,
                    8,
                    &[],
                    f64::INFINITY,
                    workspace,
                ) {
                    count += usize::from(p.fits(budget, workspace));
                    if best.as_ref().is_none_or(|old| p.work < old.work) {
                        best = Some(p);
                    }
                }
            }
            let elapsed = start.elapsed().as_secs_f64();
            let amplitude = best
                .as_ref()
                .filter(|p| p.fits(budget, workspace))
                .map(|p| super::super::contract(leaves.clone(), p.clone()) * factor);
            eprintln!(
                "ORDER {}",
                serde_json::json!({"step":depth,"edited":edited,"diffuse":diffuse,"leaves":leaves.len(),"trials":trials,"admitted":count,"min_uncut_macs":lower as f64,"min_workspace_fit_work":best.as_ref().map(|p|p.work),"cuts":best.as_ref().map(|p|p.cuts.len()),"seconds":elapsed,"budget":budget,"amplitude":amplitude.map(|v|[v.re,v.im])})
            );
        }
    }
}
