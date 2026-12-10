//! Planning-only diagnostics for methods that share work among slices.
use super::*;

/// Price a second one-entry cache on the already admitted output tree, retaining
/// the incumbent slot and the relative order of every floating-point addition.
pub(in super::super) fn second_slot(leaves: &[Leaf], mut plan: Plan, workspace: usize) -> Plan {
    let Some(primary) = plan
        .merges
        .iter()
        .position(|m| m.cache == Cache::CurrentKey)
    else {
        return plan;
    };
    if plan.merges.iter().any(|m| m.cache == Cache::AllKeys) {
        return plan;
    }
    let mut order: Vec<_> = (0..1u128 << plan.cuts.len()).collect();
    order.sort_unstable_by_key(|i| i & plan.merges[primary].mask);
    let mut nodes: Vec<_> = leaves
        .iter()
        .map(|leaf| {
            let rank = leaf.axes.iter().filter(|e| !plan.cuts.contains(e)).count();
            (rank, 0., usize::MAX)
        })
        .collect();
    let mut best = None;
    let mut saving = 0.;
    let mut windows = Vec::new();
    for (i, m) in plan.merges.iter().enumerate() {
        let (a, wa, first_a) = nodes[m.left];
        let (b, wb, first_b) = nodes[m.right];
        let first = i.min(first_a).min(first_b);
        let rank = m.axes.len();
        let total = local_work(a, b, rank) + 250. + wa + wb;
        nodes.push((rank, total, first));
        windows.push(first..=i);
    }
    for (i, m) in plan.merges.iter().enumerate() {
        // Subtree merge ranges are contiguous in a postorder tree. The interval
        // test is conservative for trees that interleave independent branches.
        if windows[i].contains(&primary) || windows[primary].contains(&i) {
            continue;
        }
        let extra = cache_bytes(m.axes.len());
        // Reserve the retained entry and a copy for producer-side permutation.
        if plan.workspace_bytes.saturating_add(2 * extra) > workspace {
            continue;
        }
        let hits = order
            .windows(2)
            .filter(|w| (w[0] ^ w[1]) & m.mask == 0)
            .count();
        let saved = hits as f64 * nodes[leaves.len() + i].1;
        if saved > saving {
            saving = saved;
            best = Some((i, hits, extra));
        }
    }
    if let Some((i, hits, bytes)) = best {
        eprintln!(
            "second-slot cuts={} hits={hits}/{} retained={bytes} estimated_saved={:.4}",
            plan.cuts.len(),
            order.len(),
            saving / plan.work
        );
        plan.merges[i].cache = Cache::AllKeys;
        plan.workspace_bytes += 2 * bytes;
        plan.work -= saving;
    }
    plan
}

// Attribute work on the actual native trees. Cache candidates must keep disjoint
// subtrees and fit together with the tree's peak. Try both outer-key priorities.
#[test]
#[ignore = "price reuse across fixed binary slice assignments"]
fn slice_reuse_headroom() {
    let circuit = crate::circuits::load_template("sycamore_sampling_53").unwrap();
    for (depth, mib, limit) in [
        (36, 16, 8),
        (40, 16, 8),
        (44, 64, 8),
        (45, 64, 16),
        (45, 256, 16),
    ] {
        let (leaves, _) = super::super::tests::folded_zero_output(&circuit, depth);
        let workspace = mib << 20;
        let plan = super::search_with_cut_limit(&leaves, 1e22, workspace, limit).unwrap();
        let slices = 1usize << plan.cuts.len();
        let mut rank = Vec::new();
        let mut depends = Vec::new();
        let mut open = Vec::new();
        let mut subtree = vec![0.; leaves.len()];
        let mut first_merge = Vec::new();
        let mut plain = 0.;
        let mut all_keys = 0.;
        let mut local_sum = 0.;
        let mut dominant = 0.;
        let mut candidates = Vec::new();
        let keys = |mask: u128| 1usize << mask.count_ones();
        for leaf in &leaves {
            let mask = plan.cuts.iter().enumerate().fold(0u128, |mask, (bit, e)| {
                mask | (u128::from(leaf.axes.contains(e)) << bit)
            });
            rank.push(leaf.axes.len() - mask.count_ones() as usize);
            depends.push(mask);
            open.push(mask);
            first_merge.push(usize::MAX);
        }
        for (i, m) in plan.merges.iter().enumerate() {
            let (a, b) = (m.left, m.right);
            let mask = depends[a] | depends[b];
            let out = m.axes.len();
            let cost = local_work(rank[a], rank[b], out) + 250.;
            plain += slices as f64 * cost;
            all_keys += keys(mask) as f64 * cost;
            let open_cost = keys(open[a] | open[b]) as f64 * cost;
            local_sum += open_cost;
            dominant = f64::max(dominant, open_cost);
            let first = i.min(first_merge[a]).min(first_merge[b]);
            let total = cost + subtree[a] + subtree[b];
            let bytes = cache_bytes(out);
            if keys(mask) < slices && bytes <= workspace - plan.peak {
                candidates.push((first, i, mask, total, bytes));
            }
            rank.push(out);
            depends.push(mask);
            open.push(open[a] ^ open[b]);
            subtree.push(total);
            first_merge.push(first);
        }
        assert_eq!(open.last(), Some(&0));
        let mut best = plain;
        for &(_, _, mask, total, _) in &candidates {
            best = best.min(plain - (slices - keys(mask)) as f64 * total);
        }
        assert!((best - plan.work).abs() < 1.);
        let mut chosen = None;
        for &(start, end, mask, total, bytes) in &candidates {
            for &(other_start, other_end, other, other_total, other_bytes) in &candidates {
                if (start <= other_end && other_start <= end)
                    || bytes + other_bytes > workspace - plan.peak
                {
                    continue;
                }
                // Slow-to-fast order: common, first-only, second-only, neither.
                let fills = if other & !mask == 0 {
                    keys(other)
                } else {
                    keys(mask | other)
                };
                let save =
                    (slices - keys(mask)) as f64 * total + (slices - fills) as f64 * other_total;
                if plain - save < best {
                    best = plain - save;
                    chosen = Some((mask, total, other, other_total));
                }
            }
        }
        if let Some((a, a_cost, b, b_cost)) = chosen {
            let mut assignments = (0..slices as u128).collect::<Vec<_>>();
            assignments.sort_unstable_by_key(|x| (x & a & b, x & a & !b, x & b & !a, x & !(a | b)));
            let saved = |mask: u128| {
                assignments
                    .windows(2)
                    .filter(|w| (w[0] ^ w[1]) & mask == 0)
                    .count() as f64
            };
            assert_eq!(plain - saved(a) * a_cost - saved(b) * b_cost, best);
        }
        assert!(local_sum <= all_keys && all_keys <= best && best <= plan.work);
        eprintln!("reuse depth={depth} mib={mib} cuts={} peak={} independent={plain:.0} current={:.0} two={best:.0} unique={all_keys:.0} early_sum={local_sum:.0} largest_merge={dominant:.0}",plan.cuts.len(),plan.peak,plan.work);
    }
}

#[test]
#[ignore = "compare refining heavy merges before or after choosing the cut indices"]
fn pre_cut_window_sweep() {
    use super::super::tests::{folded_zero_output, tree_macs};
    for (name, depth, edit, workspace) in [
        ("sycamore_sampling_53", 44, false, 64 << 20),
        ("sycamore_sampling_53", 45, false, 64 << 20),
        ("sycamore_sampling_53", 45, true, 64 << 20),
        ("sycamore_sampling_53", 49, false, 64 << 20),
        ("rewired_butterfly", 13, false, 256 << 10),
    ] {
        let mut c = super::cut_restoration::sweep_circuit(name);
        if edit {
            let layer = c.steps[..depth]
                .iter_mut()
                .rev()
                .find(|l| l.iter().any(|g| g.qubits.len() == 2))
                .unwrap();
            layer.remove(layer.iter().position(|g| g.qubits.len() == 2).unwrap());
        }
        let (leaves, factor) = folded_zero_output(&c, depth);
        let axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
        let graph = Graph::new(&leaves);
        let vertices = (0..leaves.len()).collect::<Vec<_>>();
        let trials = partition_trials(leaves.len(), 20e9);
        for early in [false, true] {
            let start = std::time::Instant::now();
            let mut rng = StdRng::seed_from_u64(42);
            let mut best: Option<Plan> = None;
            let mut min_macs = u128::MAX;
            for _ in 0..trials {
                let mut path = Vec::new();
                graph.tree(&vertices, &mut path, &mut rng);
                path = refine(axes.clone(), &path);
                if early {
                    for _ in 0..3 {
                        let Some(p) = window::refine(axes.clone(), &path) else {
                            break;
                        };
                        path = p;
                    }
                }
                min_macs = min_macs.min(tree_macs(&leaves, path.iter().copied()).into_iter().sum());
                if let Some(candidate) = price(
                    &leaves,
                    &path,
                    graph.edge_count,
                    16,
                    &[],
                    best.as_ref().map_or(f64::INFINITY, |p| p.work),
                    workspace,
                ) {
                    best = Some(candidate);
                }
            }
            let best = best.map(|p| refine_cuts(&leaves, graph.edge_count, p, workspace));
            let planning_s = start.elapsed().as_secs_f64();
            if let (Some(p), Some(width)) = (
                &best,
                std::env::var("QUANTSIM_REGION_WIDTH")
                    .ok()
                    .and_then(|s| s.parse::<usize>().ok()),
            ) {
                let start = std::time::Instant::now();
                let (next, priced) = super::local_budget::improve(&leaves, p, workspace, width);
                eprintln!("stacked step={depth} edit={edit} early={early} width={width} cuts={}/{} work={:.0}/{:.0} priced={priced} extra_s={:.5}",p.cuts.len(),next.cuts.len(),p.work,next.work,start.elapsed().as_secs_f64());
            }
            let execution = best
                .as_ref()
                .filter(|p| p.cuts.len() <= 8 && p.fits(20e9, workspace))
                .map(|p| {
                    let reference = match (name, depth, edit) {
                        ("sycamore_sampling_53", 44, false) => {
                            num_complex::Complex64::new(7.362171150588313e-9, 4.820350349188861e-9)
                        }
                        ("rewired_butterfly", 13, false) => num_complex::Complex64::new(
                            -1.6595346086741803e-6,
                            -1.2518103046237516e-6,
                        ),
                        _ => panic!(
                            "add an independent reference for newly admitted case {name} {depth}"
                        ),
                    };
                    let start = std::time::Instant::now();
                    let amplitude = super::super::contract(leaves.clone(), p.clone()) * factor;
                    let rel = (amplitude - reference).norm() / reference.norm();
                    assert!(rel < 1e-11);
                    (start.elapsed().as_secs_f64(), rel)
                });
            eprintln!("precut {name} depth={depth} edit={edit} cap={workspace} trials={trials} early={early} min_macs={min_macs} best={:?} planning_s={planning_s:.4} execution={execution:?}",best.as_ref().map(|p|(p.cuts.len(),p.work,p.peak)));
        }
    }
}
