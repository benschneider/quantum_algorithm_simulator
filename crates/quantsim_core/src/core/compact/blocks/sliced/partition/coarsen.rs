//! Compare multilevel matching with the usual recursive graph partition.
use super::*;
use rand::RngCore;
use std::time::Instant;

fn fixture(name: &str, depth: usize, edit: bool) -> (Vec<Leaf>, num_complex::Complex64) {
    let mut c = super::cut_restoration::sweep_circuit(name);
    if edit {
        let layer = c.steps[..depth]
            .iter_mut()
            .rev()
            .find(|l| l.iter().any(|g| g.qubits.len() == 2))
            .unwrap();
        layer.remove(layer.iter().position(|g| g.qubits.len() == 2).unwrap());
    }
    super::super::tests::folded_zero_output(&c, depth)
}

fn tree(
    graph: &Graph,
    axes: &[Vec<usize>],
    levels: usize,
    rng: &mut StdRng,
) -> Vec<(usize, usize)> {
    let n = axes.len();
    let mut path = Vec::with_capacity(n - 1);
    if levels == 0 {
        graph.tree(&(0..n).collect::<Vec<_>>(), &mut path, rng);
        return path;
    }
    let mut clusters: Vec<_> = axes
        .iter()
        .map(|row| Leaf {
            axes: row.clone(),
            mask: 0,
            values: Vec::new(),
        })
        .collect();
    let mut ids: Vec<_> = (0..n).collect();
    let mut reduced = Graph::new(&clusters);
    for _ in 0..levels {
        if ids.len() <= 2 {
            break;
        }
        let mut pairs = Vec::new();
        for (i, neighbors) in reduced.neighbors.iter().enumerate() {
            // Multiple graph edges joining a pair disappear in one contraction.
            let mut neighbors = neighbors.clone();
            neighbors.sort_unstable();
            for group in neighbors.chunk_by(|a, b| a == b) {
                let j = group[0];
                if j <= i {
                    continue;
                }
                let (a, b) = (clusters[i].axes.len(), clusters[j].axes.len());
                let rank = a + b - 2 * group.len();
                pairs.push((
                    rank as isize - a.max(b) as isize,
                    rank,
                    rng.next_u64(),
                    i,
                    j,
                ));
            }
        }
        pairs.sort_unstable();
        let mut used = vec![false; ids.len()];
        let mut next = Vec::new();
        let mut next_ids = Vec::new();
        for (_, _, _, i, j) in pairs {
            if used[i] || used[j] {
                continue;
            }
            used[i] = true;
            used[j] = true;
            next_ids.push(n + path.len());
            path.push((ids[i], ids[j]));
            next.push(Leaf {
                axes: outer(&clusters[i].axes, &clusters[j].axes),
                mask: 0,
                values: Vec::new(),
            });
        }
        if next.is_empty() {
            break;
        }
        for (i, cluster) in clusters.into_iter().enumerate() {
            if !used[i] {
                next_ids.push(ids[i]);
                next.push(cluster);
            }
        }
        ids = next_ids;
        clusters = next;
        reduced = Graph::new(&clusters);
    }
    let mut upper = Vec::new();
    reduced.tree(&(0..ids.len()).collect::<Vec<_>>(), &mut upper, rng);
    for (a, b) in upper {
        ids.push(n + path.len());
        path.push((ids[a], ids[b]));
    }
    postorder(n, &path)
}

// Use the matched tree as an initial ordering only. The ordinary vertex
// moves are then free to break every tentative cluster.
fn guided_tree(
    graph: &Graph,
    axes: &[Vec<usize>],
    levels: usize,
    rng: &mut StdRng,
) -> Vec<(usize, usize)> {
    let n = axes.len();
    let start = tree(graph, axes, levels, rng);
    let mut rank = vec![0; n];
    let mut todo = vec![2 * n - 2];
    let mut next = 0;
    while let Some(id) = todo.pop() {
        if id < n {
            rank[id] = next;
            next += 1;
        } else {
            let (a, b) = start[id - n];
            todo.push(b);
            todo.push(a);
        }
    }
    let guided = Graph {
        balance: graph.balance,
        traversal_rank: Some(rank),
        neighbors: graph.neighbors.clone(),
        diffuse_order: false,
        edge_count: graph.edge_count,
    };
    let mut path = Vec::with_capacity(n - 1);
    guided.tree(&(0..n).collect::<Vec<_>>(), &mut path, rng);
    path
}

#[test]
#[ignore = "price and check graph matching before recursive partition"]
fn coarsening_sweep() {
    use num_complex::Complex64;
    let filter = std::env::var("QUANTSIM_BENCH_STEP")
        .ok()
        .map(|s| s.parse::<usize>().unwrap());
    let single = std::env::var("QUANTSIM_COARSEN_LEVELS")
        .ok()
        .map(|s| s.parse::<usize>().unwrap());
    let execute = std::env::var_os("QUANTSIM_BENCH_EXECUTE").is_some();
    for (name, depth, edit, cap, reference) in [
        (
            "sycamore_sampling_53",
            36,
            false,
            16 << 20,
            Complex64::new(-1.2331894451825117e-8, -1.3483932186176834e-9),
        ),
        (
            "sycamore_sampling_53",
            40,
            false,
            16 << 20,
            Complex64::new(-3.4364072607881587e-9, 7.999040751234787e-9),
        ),
        (
            "sycamore_sampling_53",
            44,
            false,
            64 << 20,
            Complex64::new(7.362171150588313e-9, 4.820350349188861e-9),
        ),
        ("sycamore_sampling_53", 45, false, 64 << 20, Complex64::ZERO),
        ("sycamore_sampling_53", 45, true, 64 << 20, Complex64::ZERO),
        ("sycamore_sampling_53", 49, false, 64 << 20, Complex64::ZERO),
        (
            "rewired_butterfly",
            13,
            false,
            256 << 10,
            Complex64::new(-1.6595346086741803e-6, -1.2518103046237516e-6),
        ),
    ] {
        if filter.is_some_and(|f| f != depth) {
            continue;
        }
        let (leaves, factor) = fixture(name, depth, edit);
        let axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
        let graph = Graph::new(&leaves);
        let trials = partition_trials(leaves.len(), 20e9);
        let limit = 20e9 - trials as f64 * trial_charge(leaves.len());
        for levels in 0..=7 {
            if single.is_some_and(|f| f != levels) {
                continue;
            }
            let mut rng = StdRng::seed_from_u64(42);
            let start = Instant::now();
            let mut strict: Option<Plan> = None;
            let mut relaxed: Option<Plan> = None;
            for _ in 0..trials {
                let path = if levels < 5 {
                    tree(&graph, &axes, levels, &mut rng)
                } else {
                    guided_tree(&graph, &axes, levels - 5, &mut rng)
                };
                let path = refine(axes.clone(), &path);
                for (max_cuts, budget, dest) in [(8, limit, &mut strict), (16, 1e22, &mut relaxed)]
                {
                    if let Some(p) = price(
                        &leaves,
                        &path,
                        graph.edge_count,
                        max_cuts,
                        &[],
                        dest.as_ref().map_or(budget, |p| p.work),
                        cap,
                    ) {
                        *dest = Some(p)
                    }
                }
            }
            let strict = strict.map(|p| refine_cuts(&leaves, graph.edge_count, p, cap));
            let relaxed = relaxed.map(|p| refine_cuts(&leaves, graph.edge_count, p, cap));
            let stats = |p: &Plan| (p.cuts.len(), p.work, p.peak);
            eprintln!("matching fixture={name} step={depth} edit={edit} cap={cap} levels={levels} trials={trials} strict={:?} diagnostic={:?} plan_s={:.5}",strict.as_ref().map(stats),relaxed.as_ref().map(stats),start.elapsed().as_secs_f64());
            if execute {
                if let Some(p) = strict {
                    assert!(p.fits(limit, cap));
                    let start = Instant::now();
                    let amp = super::super::contract(leaves.clone(), p) * factor;
                    eprintln!(
                        "value step={depth} edit={edit} levels={levels} z={amp:?} sec={:.5}",
                        start.elapsed().as_secs_f64()
                    );
                    assert_ne!(
                        reference,
                        Complex64::ZERO,
                        "new admission needs independent reference"
                    );
                    assert!((reference - amp).norm() / reference.norm() < 1e-11);
                }
            }
        }
    }
}

// A research interop check: export axes only, then price and execute the
// independent order using the same native tensors and accounting as above.
fn research_cut_limit() -> usize {
    let limit = std::env::var("QUANTSIM_CUT_LIMIT")
        .map_or(16, |s| s.parse().expect("cut limit must be an integer"));
    assert!((8..=30).contains(&limit));
    limit
}

#[test]
#[ignore = "compare an independent planner on the exact native tensor network"]
fn external_order_check() {
    let dir = std::path::PathBuf::from(std::env::var_os("QUANTSIM_TREE_DIR").unwrap());
    let cut_limit = research_cut_limit();
    let workspace_mib = std::env::var("QUANTSIM_REPLAY_MIB")
        .map_or(64, |s| s.parse::<usize>().expect("expected a MiB count"));
    let workspace = workspace_mib
        .checked_mul(1 << 20)
        .expect("workspace exceeds usize");
    for (depth, edit) in [(44, false), (45, false), (45, true), (49, false)] {
        let (leaves, factor) = fixture("sycamore_sampling_53", depth, edit);
        let axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
        let name = format!("step{depth}-{edit}");
        if std::env::var("QUANTSIM_TREE_CASE").is_ok_and(|s| s != name) {
            continue;
        }
        if std::env::var_os("QUANTSIM_EXPORT_AXES").is_some() {
            std::fs::write(
                dir.join(format!("{name}-axes.json")),
                serde_json::to_vec(&axes).unwrap(),
            )
            .unwrap();
            continue;
        }
        #[derive(serde::Deserialize)]
        struct Saved {
            axes: Vec<Vec<usize>>,
            candidates: Vec<(String, Vec<(usize, usize)>, Vec<usize>)>,
        }
        let saved: Saved = serde_json::from_slice(
            &std::fs::read(dir.join(format!(
                "{name}-{}.json",
                std::env::var("QUANTSIM_TREE_SOURCE").unwrap_or_else(|_| "trees".into())
            )))
            .unwrap(),
        )
        .unwrap();
        assert_eq!(saved.axes, axes);
        let edges = Graph::new(&leaves).edge_count;
        let mut best: Option<Plan> = None;
        let mut best_eight = f64::INFINITY;
        for (label, path, cuts) in saved.candidates {
            let mut used = vec![false; 2 * leaves.len() - 1];
            assert_eq!(path.len(), leaves.len() - 1);
            for (i, &(a, b)) in path.iter().enumerate() {
                assert!(
                    a != b && a < leaves.len() + i && b < leaves.len() + i && !used[a] && !used[b]
                );
                used[a] = true;
                used[b] = true;
            }
            let mut uniq = std::collections::HashSet::new();
            assert!(cuts
                .iter()
                .all(|e| *e < edges && uniq.insert(e) && axes.iter().any(|v| v.contains(e))));
            let path = postorder(leaves.len(), &path);
            for fixed in [&[][..], cuts.as_slice()] {
                if fixed.len() > cut_limit {
                    continue;
                }
                for limit in [8, cut_limit] {
                    if fixed.len() > limit {
                        continue;
                    }
                    let priced = if std::env::var_os("QUANTSIM_ONLY_FIXED_LAYOUT").is_some() {
                        if fixed.is_empty() || limit != cut_limit {
                            continue;
                        }
                        let price_fixed = if std::env::var_os("QUANTSIM_REPLAY_RANK21").is_some() {
                            super::price_at_rank::<true, 21>
                        } else {
                            price_tree::<true>
                        };
                        price_fixed(&leaves, &path, edges, fixed.len(), fixed, 1e22, workspace)
                    } else {
                        price(&leaves, &path, edges, limit, fixed, 1e22, workspace)
                    };
                    if let Some(p) = priced {
                        let p = refine_cuts(&leaves, edges, p, workspace);
                        if p.cuts.len() <= 8 {
                            best_eight = best_eight.min(p.work)
                        }
                        if best.as_ref().is_none_or(|old| p.work < old.work) {
                            eprintln!("external step={depth} edit={edit} {label} fixed={} limit={limit} cuts={} work={:.0} peak={}",fixed.len(),p.cuts.len(),p.work,p.peak);
                            best = Some(p);
                        }
                    }
                }
            }
        }
        eprintln!("external best_eight step={depth} edit={edit} work={best_eight}");
        if let Some(p) = best {
            let (mut p, _) = super::local_budget::improve(&leaves, &p, workspace, 6);
            if std::env::var_os("QUANTSIM_REPAIR_HINT").is_some() {
                let started = Instant::now();
                let previous = p.work;
                p = repair_hint(&leaves, p, edges, workspace);
                eprintln!(
                    "hint repair work {previous:.0} -> {:.0} in {:.6}s",
                    p.work,
                    started.elapsed().as_secs_f64()
                );
            }
            if std::env::var_os("QUANTSIM_RESTORE_LAYOUT").is_some() {
                let start = Instant::now();
                let before = (p.cuts.len(), p.work);
                (p, _) = restore_layout_cuts(&leaves, p, workspace, 1e22);
                eprintln!(
                    "layout restoration {before:?} -> ({}, {:.0}) in {:.6}s",
                    p.cuts.len(),
                    p.work,
                    start.elapsed().as_secs_f64()
                );
            }
            #[cfg(not(target_arch = "wasm32"))]
            if std::env::var_os("QUANTSIM_DISTANCE_SPLIT").is_some() {
                let start = Instant::now();
                if let Some(candidate) =
                    super::distance_split::improve(&leaves, &p, workspace, |_| true)
                {
                    eprintln!("distance split {} -> {} in {:?}", p.work, candidate.work, start.elapsed());
                    p = candidate;
                }
            }
            p = super::cut_restoration::probe_exchange(&leaves, p, workspace);
            eprintln!(
                "external final step={depth} edit={edit} cuts={} work={:.0} workspace={}",
                p.cuts.len(),
                p.work,
                p.workspace_bytes
            );
            let key = std::env::var("QUANTSIM_TREE_EXECUTE").unwrap_or_default();
            if let Some(file) = std::env::var_os("QUANTSIM_PARITY_EXPORT") {
                let values: Vec<Vec<_>> = leaves
                    .iter()
                    .map(|l| {
                        assert_eq!(l.mask, 0);
                        l.values.iter().map(|z| [z.re, z.im]).collect()
                    })
                    .collect();
                let path: Vec<_> = p.merges.iter().map(|m| (m.left, m.right)).collect();
                let export = serde_json::json!({"axes": axes, "path": path, "cuts": p.cuts, "values": values, "factor": [factor.re, factor.im]});
                assert_eq!(
                    std::env::var("QUANTSIM_TREE_CASE").as_deref(),
                    Ok(name.as_str())
                );
                std::fs::write(file, serde_json::to_vec(&export).unwrap()).unwrap();
            }
            if std::env::var_os("QUANTSIM_SAMPLE_SLICES").is_some() {
                let last = (1u128 << p.cuts.len()) - 1;
                let keys = std::env::var("QUANTSIM_SLICE_KEYS").map_or_else(
                    |_| vec![0, last, 0x40523d & last, 0xb1792e & last],
                    |raw| raw.split(',').map(|k| k.parse::<u128>().unwrap()).collect(),
                );
                assert!(keys.iter().all(|&k| k <= last));
                let mut packed = leaves.clone();
                for leaf in &mut packed {
                    super::super::pack_rows(leaf, &p.cuts);
                }
                let tick = Instant::now();
                let values = super::super::evaluate::slice_batch(&packed, &p.merges, &keys);
                for (key, z) in keys.into_iter().zip(values) {
                    eprintln!("slice {key} {:?}", z * factor);
                }
                eprintln!("slice batch seconds={:.5}", tick.elapsed().as_secs_f64());
            }
            if key == name {
                let budget = std::env::var("QUANTSIM_TREE_WORK")
                    .unwrap()
                    .parse::<f64>()
                    .unwrap();
                assert!(p.fits(budget, workspace));
                let start = Instant::now();
                let z = super::super::contract(leaves, p) * factor;
                if depth == 45 {
                    // Independent Cirq tensors at the editor's stored binary32 angles.
                    let reference = if edit {
                        num_complex::Complex64::new(7.01893345527178e-9, 6.119081473159866e-9)
                    } else {
                        num_complex::Complex64::new(-6.924789754959908e-9, 4.387091656997026e-9)
                    };
                    assert!((z - reference).norm() <= 1e-11 * reference.norm());
                }
                eprintln!(
                    "external amplitude step={depth} edit={edit} z={z:?} s={:.5}",
                    start.elapsed().as_secs_f64()
                );
            }
        } else if std::env::var("QUANTSIM_TREE_EXECUTE").is_ok_and(|s| s == name) {
            panic!("requested replay has no admissible contraction order");
        }
    }
}

// Fix most old cut bits and allow the ordinary planner to replace the rest.
// Always reprice on the new graph, even if all matched leaf labels agree.
fn repair_hint(leaves: &[Leaf], mut best: Plan, edges: usize, workspace: usize) -> Plan {
    for _ in 0..3 {
        let work = best.work;
        let cuts = best.cuts.clone();
        let path: Vec<_> = best.merges.iter().map(|m| (m.left, m.right)).collect();
        for i in 0..cuts.len() {
            for j in i..cuts.len() {
                let fixed: Vec<_> = cuts
                    .iter()
                    .enumerate()
                    .filter_map(|(k, &c)| (k != i && k != j).then_some(c))
                    .collect();
                if let Some(p) = price(leaves, &path, edges, cuts.len(), &fixed, 1e22, workspace) {
                    let p = refine_cuts(leaves, edges, p, workspace);
                    if p.work < best.work {
                        best = p;
                    }
                }
            }
        }
        if best.work >= work {
            break;
        }
        best = super::local_budget::improve(leaves, &best, workspace, 6).0;
    }
    best
}

// Keep the lowest fully priced schedule from a deterministic stream of
// candidates. Extra trials change planning time, never the workspace cap.
#[test]
#[ignore = "measure progress with a larger offline search budget"]
fn matched_portfolio() {
    let dir = std::path::PathBuf::from(std::env::var_os("QUANTSIM_TREE_DIR").unwrap());
    let cut_limit = research_cut_limit();
    for (depth, edit) in [(45, false), (45, true), (49, false)] {
        if std::env::var("QUANTSIM_TREE_CASE").is_ok_and(|s| s != format!("step{depth}-{edit}")) {
            continue;
        }
        let (leaves, _) = fixture("sycamore_sampling_53", depth, edit);
        let axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
        let graph = Graph::new(&leaves);
        let workspace = 64 << 20;
        let mut rng = StdRng::seed_from_u64(42);
        let start = Instant::now();
        let mut best: Option<Plan> = None;
        for i in 0..1536 {
            let family = i % 3;
            let path = match family {
                0 => tree(&graph, &axes, 0, &mut rng),
                1 => tree(&graph, &axes, 1, &mut rng),
                _ => guided_tree(&graph, &axes, 1, &mut rng),
            };
            let path = refine(axes.clone(), &path);
            let ceiling = best.as_ref().map_or(1e22, |p| 1.5 * p.work);
            if let Some(p) = price(
                &leaves,
                &path,
                graph.edge_count,
                cut_limit,
                &[],
                ceiling,
                workspace,
            ) {
                let p = refine_cuts(&leaves, graph.edge_count, p, workspace);
                let (p, _) = super::local_budget::improve(&leaves, &p, workspace, 6);
                if best.as_ref().is_none_or(|b| p.work < b.work) {
                    best = Some(p)
                }
            }
            if [47, 191, 767, 1535].contains(&i) {
                eprintln!(
                    "portfolio {depth} edit={edit} trials={} best={:?} planning_s={:.4}",
                    i + 1,
                    best.as_ref().map(|p| (p.cuts.len(), p.work, p.peak)),
                    start.elapsed().as_secs_f64()
                );
            }
        }
        if let Some(p) = best {
            let path = p
                .merges
                .iter()
                .map(|m| (m.left, m.right))
                .collect::<Vec<_>>();
            let saved =
                serde_json::json!({"axes":axes,"candidates":[["native-portfolio",path,p.cuts]]});
            std::fs::write(
                dir.join(format!("step{depth}-{edit}-native.json")),
                serde_json::to_vec(&saved).unwrap(),
            )
            .unwrap();
        }
    }
}

#[test]
#[ignore = "search on a partially sliced network, pricing the full sum"]
fn partition_after_slicing() {
    let dir = std::path::PathBuf::from(std::env::var_os("QUANTSIM_TREE_DIR").unwrap());
    let name = std::env::var("QUANTSIM_TREE_CASE").unwrap();
    let (prefix, edit) = name.strip_prefix("step").unwrap().split_once('-').unwrap();
    let (leaves, _) = fixture(
        "sycamore_sampling_53",
        prefix.parse().unwrap(),
        edit.parse().unwrap(),
    );
    let edges = Graph::new(&leaves).edge_count;
    let axes: Vec<_> = leaves.iter().map(|l| l.axes.clone()).collect();
    let saved: serde_json::Value =
        serde_json::from_slice(&std::fs::read(dir.join(format!("{name}-native.json"))).unwrap())
            .unwrap();
    assert_eq!(saved["axes"], serde_json::json!(axes));
    let old: Vec<usize> = serde_json::from_value(saved["candidates"][0][2].clone()).unwrap();
    let limit = research_cut_limit();
    let mut best: Option<Plan> = None;
    for count in [0, 4, 8, 12, 16] {
        if count > old.len().min(limit) {
            continue;
        }
        let started = Instant::now();
        let mut rng = StdRng::seed_from_u64(311);
        let mut hits = 0;
        let mut family_best = f64::INFINITY;
        for _ in 0..512 {
            let mut fixed = old.clone();
            fixed.shuffle(&mut rng);
            fixed.truncate(count);
            let reduced: Vec<_> = axes
                .iter()
                .map(|a| Leaf {
                    axes: a.iter().copied().filter(|e| !fixed.contains(e)).collect(),
                    values: Vec::new(),
                    mask: 0,
                })
                .collect();
            let shape: Vec<_> = reduced.iter().map(|l| l.axes.clone()).collect();
            let graph = Graph::new(&reduced);
            let path = refine(shape.clone(), &tree(&graph, &shape, 0, &mut rng));
            if let Some(p) = price(&leaves, &path, edges, limit, &fixed, 1e22, 64 << 20) {
                hits += 1;
                family_best = family_best.min(p.work);
                if best.as_ref().is_none_or(|b| p.work < 1.5 * b.work) {
                    let p = refine_cuts(&leaves, edges, p, 64 << 20);
                    let p = super::local_budget::improve(&leaves, &p, 64 << 20, 6).0;
                    if best.as_ref().is_none_or(|b| p.work < b.work) {
                        best = Some(p);
                    }
                }
            }
        }
        eprintln!(
            "seed cuts={count} hits={hits}/512 raw={family_best} best={:?} sec={:.4}",
            best.as_ref().map(|p| (p.cuts.len(), p.work)),
            started.elapsed().as_secs_f64()
        );
    }
    if let Some(p) = best {
        let path: Vec<_> = p.merges.iter().map(|m| (m.left, m.right)).collect();
        let output = serde_json::json!({"axes": axes, "candidates": [["partial",path,p.cuts]]});
        std::fs::write(
            dir.join(format!("{name}-partial{limit}.json")),
            serde_json::to_vec(&output).unwrap(),
        )
        .unwrap();
    }
}

#[test]
fn matching_preserves_parallel_edges_and_independent_factors() {
    use num_complex::Complex64;
    let axes = vec![
        vec![0, 1, 2],
        vec![1, 0],
        vec![2, 3],
        vec![3],
        vec![4],
        vec![4],
        vec![],
    ];
    let leaves: Vec<_> = axes
        .iter()
        .enumerate()
        .map(|(i, a)| Leaf {
            axes: a.clone(),
            mask: 0,
            values: (0..1 << a.len())
                .map(|v| Complex64::new((i + v + 1) as f64, (v as f64) - 1.))
                .collect(),
        })
        .collect();
    let reference: Complex64 = (0usize..32)
        .map(|bits| {
            leaves
                .iter()
                .map(|l| {
                    let i = l.axes.iter().fold(0, |i, &e| 2 * i + ((bits >> e) & 1));
                    l.values[i]
                })
                .product::<Complex64>()
        })
        .sum();
    let graph = Graph::new(&leaves);
    let mut rng = StdRng::seed_from_u64(42);
    for levels in 0..=4 {
        for path in [
            tree(&graph, &axes, levels, &mut rng),
            guided_tree(&graph, &axes, levels, &mut rng),
        ] {
            let plan = price(&leaves, &path, 5, 1, &[1], 1e12, 1 << 20).unwrap();
            assert_eq!(super::super::contract(leaves.clone(), plan), reference);
        }
    }
}
