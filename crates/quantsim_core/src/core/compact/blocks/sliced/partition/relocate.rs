//! Move a subtree across the contraction tree, keeping its internal order.
use super::{local_work, postorder_from, price, Leaf, Plan};

type Pair = (usize, usize);

struct Move {
    delta: f64,
    source: usize,
    target: usize,
}

// Keep a short list so the full planner can price memory, cut reuse and both
// child evaluation orders before accepting a move.
fn candidates(axes: &[Vec<usize>], path: &[Pair], edge_count: usize) -> Vec<Move> {
    let n = path.len() + 1;
    let root = axes.len() - 1;
    let mut parent = vec![root; axes.len()];
    for (v, &(a, b)) in path.iter().enumerate() {
        parent[a] = n + v;
        parent[b] = n + v;
    }
    let mut marked = vec![false; edge_count];
    let mut best: Vec<Move> = Vec::new();
    for source in 0..root {
        let p = parent[source];
        let (a, b) = path[p - n];
        let sibling = if a == source { b } else { a };
        for &edge in &axes[source] {
            marked[edge] = true;
        }
        let branch = axes[source].len();
        let mut ranks: Vec<_> = axes
            .iter()
            .map(|edges| {
                let common = edges.iter().filter(|&&e| marked[e]).count();
                (edges.len(), edges.len() + branch - 2 * common)
            })
            .collect();
        for &edge in &axes[source] {
            marked[edge] = false;
        }

        // Removing the source toggles its boundary along the old spine.
        let mut delta = -local_work(branch, ranks[sibling].0, ranks[p].0);
        let mut prev = p;
        while prev != root {
            let v = parent[prev];
            let (a, b) = path[v - n];
            let other = if a == prev { b } else { a };
            delta += local_work(ranks[prev].1, ranks[other].0, ranks[v].1)
                - local_work(ranks[prev].0, ranks[other].0, ranks[v].0);
            ranks[prev] = (ranks[prev].1, ranks[prev].0);
            prev = v;
        }
        ranks[root] = (ranks[root].1, ranks[root].0);
        let mut stack = vec![(if p == root { sibling } else { root }, delta)];
        while let Some((target, ancestors)) = stack.pop() {
            let (plain, joined) = ranks[target];
            let delta = ancestors + local_work(plain, branch, joined);
            if delta < 0. && (best.len() < 8 || delta < best.last().unwrap().delta) {
                let at = best.partition_point(|x| x.delta <= delta);
                best.insert(
                    at,
                    Move {
                        delta,
                        source,
                        target,
                    },
                );
                best.truncate(8);
            }
            if target < n {
                continue;
            }
            let (a, b) = path[target - n];
            let (a, b) = (
                if a == p { sibling } else { a },
                if b == p { sibling } else { b },
            );
            let offset = ancestors - local_work(ranks[a].0, ranks[b].0, plain);
            stack.push((a, offset + local_work(ranks[a].1, ranks[b].0, joined)));
            stack.push((b, offset + local_work(ranks[a].0, ranks[b].1, joined)));
        }
    }
    best
}

fn moved(path: &[Pair], s: usize, t: usize, reverse: bool) -> Vec<Pair> {
    let n = path.len() + 1;
    let p = path.iter().position(|&(a, b)| a == s || b == s).unwrap() + n;
    let (a, b) = path[p - n];
    let sibling = if a == s { b } else { a };
    let replace = |v| {
        let v = if v == p { sibling } else { v };
        if v == t {
            p
        } else {
            v
        }
    };
    let mut children: Vec<_> = path
        .iter()
        .map(|&(a, b)| (replace(a), replace(b)))
        .collect();
    children[p - n] = if reverse { (t, s) } else { (s, t) };
    postorder_from(n, &children, replace(2 * n - 2))
}

const PASSES: usize = 4;

// Reuse the partition planner's per-trial quadratic charge. The caller pays
// serial planning time even if the subsequent contractions use several workers.
fn search_charge(leaves: usize, workers: usize) -> f64 {
    PASSES as f64 * super::trial_charge(leaves) * workers as f64
}

fn can_amortize(charge: f64, work: f64, budget: f64) -> bool {
    // Plan a first read only when the search charge fits both 1% of the
    // incumbent and the budget remaining if every candidate is rejected.
    charge <= 0.01 * work && charge + work < budget
}

pub(super) fn for_readout(
    leaves: &[Leaf],
    baseline: Plan,
    workspace: usize,
    budget: f64,
) -> (Plan, f64) {
    if baseline.cuts.is_empty() || !baseline.merges.last().is_some_and(|m| m.axes.is_empty()) {
        return (baseline, budget);
    }
    let workers = rayon::current_num_threads();
    let charge = search_charge(leaves.len(), workers);
    #[cfg(test)]
    let mode = std::env::var_os("QUANTSIM_BRANCH_MOVE");
    #[cfg(test)]
    if mode.as_deref().is_some_and(|m| m == "off") {
        return (baseline, budget);
    }
    #[cfg(test)]
    let forced = mode.as_deref().is_some_and(|m| m == "1" || m == "screen");
    #[cfg(not(test))]
    let forced = false;
    if !forced && !can_amortize(charge, baseline.work, budget) {
        #[cfg(test)]
        if std::env::var_os("QUANTSIM_BRANCH_TRACE").is_some() {
            eprintln!(
                "branch decision=skip leaves={} workers={workers} charge={charge} work={}",
                leaves.len(),
                baseline.work
            );
        }
        return (baseline, budget);
    }
    let edges = leaves
        .iter()
        .flat_map(|l| &l.axes)
        .max()
        .map_or(0, |e| e + 1);
    let candidate = improve(leaves, baseline.clone(), edges, workspace);
    let accept = (forced || baseline.work - candidate.work >= charge) && {
        let work = |p: &Plan| {
            super::super::super::evaluate::sliced_kernel_work(leaves, &p.merges, &p.cuts)
        };
        work(&candidate).dominates(&work(&baseline))
    };
    #[cfg(test)]
    let accept = mode.as_deref().is_some_and(|m| m == "1") || accept;
    #[cfg(test)]
    if std::env::var_os("QUANTSIM_BRANCH_TRACE").is_some() {
        eprintln!(
            "branch decision={} leaves={} workers={workers} charge={charge} work={} candidate={}",
            if accept { "accept" } else { "keep" },
            leaves.len(),
            baseline.work,
            candidate.work
        );
    }
    (if accept { candidate } else { baseline }, budget - charge)
}

pub(super) fn improve(leaves: &[Leaf], mut plan: Plan, edges: usize, workspace: usize) -> Plan {
    for _ in 0..PASSES {
        let n = leaves.len();
        let path: Vec<_> = plan.merges.iter().map(|m| (m.left, m.right)).collect();
        let axes: Vec<_> = leaves
            .iter()
            .map(|l| {
                l.axes
                    .iter()
                    .copied()
                    .filter(|e| !plan.cuts.contains(e))
                    .collect()
            })
            .chain(plan.merges.iter().map(|m| m.axes.clone()))
            .collect();
        debug_assert_eq!(axes.len(), 2 * n - 1);
        let mut changed = false;
        for m in candidates(&axes, &path, edges) {
            for reverse in [false, true] {
                let next = moved(&path, m.source, m.target, reverse);
                if let Some(candidate) = price(
                    leaves,
                    &next,
                    edges,
                    plan.cuts.len(),
                    &plan.cuts,
                    plan.work,
                    workspace,
                ) {
                    plan = candidate;
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    plan
}

#[cfg(test)]
mod tests {
    use super::super::outer;
    use super::*;
    use num_complex::Complex64;

    fn expanded(leaves: &[Leaf], path: &[Pair], cuts: &[usize]) -> (Vec<Vec<usize>>, f64) {
        let mut axes: Vec<Vec<_>> = leaves
            .iter()
            .map(|l| {
                l.axes
                    .iter()
                    .copied()
                    .filter(|e| !cuts.contains(e))
                    .collect()
            })
            .collect();
        let mut cost = 0.;
        for &(a, b) in path {
            let out = outer(&axes[a], &axes[b]);
            cost += local_work(axes[a].len(), axes[b].len(), out.len());
            axes.push(out);
        }
        (axes, cost)
    }

    #[test]
    #[ignore = "measure execution with both native contraction plans already built"]
    fn replay_branch_orders() {
        use super::super::super::{contract, tests::folded_zero_output};
        assert!(std::env::var_os("QUANTSIM_BRANCH_MOVE").is_none());
        let circuit = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        for (depth, reference) in [
            (
                36,
                Complex64::new(-1.2331894451825117e-8, -1.3483932186176834e-9),
            ),
            (
                40,
                Complex64::new(-3.4364072607881587e-9, 7.999040751234787e-9),
            ),
            (
                44,
                Complex64::new(7.362171150588313e-9, 4.820350349188861e-9),
            ),
        ] {
            let (leaves, factor) = folded_zero_output(&circuit, depth);
            let baseline = super::super::search_with_cut_limit(&leaves, 20e9, 64 << 20, 8).unwrap();
            let edges = leaves.iter().flat_map(|l| l.axes.iter()).max().unwrap() + 1;
            let start = std::time::Instant::now();
            let moved = improve(&leaves, baseline.clone(), edges, 64 << 20);
            let search_s = start.elapsed().as_secs_f64();
            eprintln!(
                "setup step={depth} search_s={search_s:.9} baseline_work={} moved_work={}",
                baseline.work, moved.work
            );
            for trial in 0..3 {
                for use_move in [trial % 2 == 1, trial % 2 == 0] {
                    let plan = if use_move { &moved } else { &baseline };
                    let (inputs, plan) = (leaves.clone(), plan.clone());
                    let start = std::time::Instant::now();
                    let z = contract(inputs, plan) * factor;
                    let seconds = start.elapsed().as_secs_f64();
                    let err = (z - reference).norm() / reference.norm();
                    assert!(err < 1e-11);
                    eprintln!("replay step={depth} trial={trial} move={use_move} seconds={seconds:.9} relative_error={err:e}");
                }
            }
        }
    }

    #[test]
    #[ignore = "held-out comparison of packing-aware relocation on a butterfly circuit"]
    fn butterfly_branch_orders() {
        use super::super::super::super::evaluate::sliced_kernel_work;
        use super::super::super::{contract, tests::folded_zero_output};
        assert!(std::env::var_os("QUANTSIM_BRANCH_MOVE").is_none());
        let mut circuit = crate::circuits::load_template("butterfly_scrambler_32").unwrap();
        for (edit, reference) in [
            (
                false,
                Complex64::new(1.1276413237512575e-6, 1.5511492435611738e-6),
            ),
            (
                true,
                Complex64::new(9.194967606453666e-7, 2.154682450148461e-6),
            ),
        ] {
            if edit {
                circuit.steps[7][0].id = crate::core::gates::Gate::CYPow;
            }
            let (leaves, factor) = folded_zero_output(&circuit, 12);
            let edges = leaves.iter().flat_map(|l| l.axes.iter()).max().unwrap() + 1;
            for cap in [16 << 10, 64 << 10, 256 << 10] {
                let Some(base) = super::super::search_with_cut_limit(&leaves, 2e9, cap, 8) else {
                    eprintln!("butterfly edit={edit} cap={cap} declined");
                    continue;
                };
                let charge = search_charge(leaves.len(), 1);
                assert!(
                    !can_amortize(charge, base.work, 2e9),
                    "unexpected first-call admission"
                );
                eprintln!(
                    "butterfly first-call edit={edit} cap={cap} leaves={} charge={charge} work={}",
                    leaves.len(),
                    base.work
                );
                if base.cuts.is_empty() {
                    eprintln!("butterfly edit={edit} cap={cap} uncut");
                    continue;
                }
                let tick = std::time::Instant::now();
                let new = improve(&leaves, base.clone(), edges, cap);
                let before = sliced_kernel_work(&leaves, &base.merges, &base.cuts);
                let after = sliced_kernel_work(&leaves, &new.merges, &new.cuts);
                let accept = after.dominates(&before);
                eprintln!("butterfly edit={edit} cap={cap} cuts={} accept={accept} same={} search_s={:.9} before={before:?} after={after:?}",
                    base.cuts.len(), base.work == new.work, tick.elapsed().as_secs_f64());
                for trial in 0..3 {
                    for use_move in [trial % 2 == 1, trial % 2 == 0] {
                        let plan = if use_move { &new } else { &base };
                        let (inputs, plan) = (leaves.clone(), plan.clone());
                        let start = std::time::Instant::now();
                        let z = contract(inputs, plan) * factor;
                        let sec = start.elapsed().as_secs_f64();
                        let err = (z - reference).norm() / reference.norm();
                        assert!(err < 1e-11, "butterfly {z} {err}");
                        eprintln!("butterfly run edit={edit} cap={cap} trial={trial} move={use_move} seconds={sec:.9} relative={err:e}");
                    }
                }
            }
        }
    }

    #[test]
    #[ignore = "check first-call planning through the public amplitude API"]
    fn native_public_first_lookup() {
        use crate::core::compact::AmplitudeBatchMethod;
        let circuit = crate::circuits::load_template("sycamore_sampling_53").unwrap();
        let reference = Complex64::new(-3.4364072607881587e-9, 7.999040751234787e-9);
        let start = std::time::Instant::now();
        let batch = circuit
            .amplitudes_prefix(40, &[crate::BasisIndex::from(0u32)])
            .unwrap();
        let elapsed = start.elapsed();
        let err = (batch.amplitudes()[0] - reference).norm() / reference.norm();
        eprintln!(
            "public step=40 route={:?} seconds={:.9} relative_error={err:e}",
            batch.method(),
            elapsed.as_secs_f64()
        );
        assert_eq!(batch.method(), AmplitudeBatchMethod::Blocks);
        assert!(err < 1e-11);
    }

    #[test]
    fn first_lookup_charges_search_even_if_the_candidate_loses() {
        let cost = search_charge(100, 1);
        assert!(can_amortize(cost, 100. * cost, 102. * cost));
        assert!(!can_amortize(cost, 100. * cost - 1., 102. * cost));
        assert!(!can_amortize(cost, 100. * cost, 101. * cost));
        assert!(!can_amortize(
            search_charge(100, 4),
            100. * cost,
            f64::INFINITY
        ));
    }

    #[test]
    fn best_relocations_match_exhaustive_rebuilding_and_complex_contraction() {
        let n = 8;
        let path = [(0, 4), (1, 5), (2, 6), (3, 7), (8, 9), (10, 11), (12, 13)];
        for edit in [false, true] {
            let mut leaves: Vec<_> = (0..n)
                .map(|i| Leaf {
                    axes: vec![i, (i + 1) % n],
                    mask: 0,
                    values: Vec::new(),
                })
                .collect();
            // A new link changes the subtree boundaries and the complex tensors.
            if edit {
                leaves[0].axes.push(8);
                leaves[3].axes.push(8);
            }
            for (i, l) in leaves.iter_mut().enumerate() {
                l.values = (0..1 << l.axes.len())
                    .map(|k| {
                        Complex64::new(((5 * i + k) % 7) as f64 - 2., ((i + 3 * k) % 5) as f64 - 2.)
                    })
                    .collect();
            }
            let cuts = [2];
            let edges = n + usize::from(edit);
            let (axes, base) = expanded(&leaves, &path, &cuts);
            let mut descendants: Vec<_> = (0..n).map(|i| 1u64 << i).collect();
            for (i, &(a, b)) in path.iter().enumerate() {
                descendants.push((1 << (n + i)) | descendants[a] | descendants[b]);
            }
            let mut brute = Vec::new();
            for s in 0..2 * n - 2 {
                let p = n + path.iter().position(|&(a, b)| a == s || b == s).unwrap();
                for t in 0..2 * n - 1 {
                    if t == p || descendants[s] & (1 << t) != 0 {
                        continue;
                    }
                    let (_, work) = expanded(&leaves, &moved(&path, s, t, false), &cuts);
                    if work < base {
                        brute.push(work - base);
                    }
                }
            }
            brute.sort_by(f64::total_cmp);
            brute.truncate(8);
            let selected = candidates(&axes, &path, edges);
            assert_eq!(selected.iter().map(|m| m.delta).collect::<Vec<_>>(), brute);
            for m in selected {
                for reverse in [false, true] {
                    let next = moved(&path, m.source, m.target, reverse);
                    assert_eq!(expanded(&leaves, &next, &cuts).1 - base, m.delta);
                }
            }
            let cap = 65536;
            let plan = price(&leaves, &path, edges, 1, &cuts, 1e12, cap).unwrap();
            let old = plan.work;
            let plan = improve(&leaves, plan, edges, cap);
            assert!(plan.fits(old, cap));
            let expected: Complex64 = (0usize..1 << edges)
                .map(|assignment| {
                    leaves
                        .iter()
                        .map(|l| {
                            l.values[l
                                .axes
                                .iter()
                                .fold(0, |i, e| 2 * i + ((assignment >> e) & 1))]
                        })
                        .product::<Complex64>()
                })
                .sum();
            assert_ne!(expected, Complex64::ZERO);
            assert_eq!(super::super::super::contract(leaves, plan), expected);
        }
    }
}
