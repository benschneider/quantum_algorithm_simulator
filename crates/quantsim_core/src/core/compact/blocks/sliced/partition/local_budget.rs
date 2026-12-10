//! Research probe: reorder one region under the actual live-buffer limit.
use super::*;
use std::time::Instant;

type Pair = (usize, usize);
type Choice = (usize, usize); // subset mask, entry in its Pareto frontier

#[derive(Clone, Copy)]
struct Order {
    work: f64,
    peak: usize,
    children: Option<(Choice, Choice)>,
}

fn bytes(rank: usize) -> usize {
    size_of::<num_complex::Complex64>() << rank
}

// Both orders use the same contraction kernel. Keep the evaluation order
// whose held sibling needs less additional space.
fn peak(left: usize, right: usize, left_bytes: usize, kernel: usize) -> usize {
    left.max(left_bytes + right).max(kernel)
}

fn region(frontier: &[usize], axes: &[Vec<usize>], peaks: &[usize], cap: usize) -> Vec<Vec<Order>> {
    let count = 1 << frontier.len();
    let mut orders = vec![Vec::<Order>::new(); count];
    let mut boundary = vec![Vec::<usize>::new(); count];
    for set in 1usize..count {
        let first = set.trailing_zeros() as usize;
        let rest = set & (set - 1);
        let id = frontier[first];
        boundary[set] = outer(&boundary[rest], &axes[id]);
        if rest == 0 {
            if peaks[id] <= cap {
                orders[set].push(Order {
                    work: 0.,
                    peak: peaks[id],
                    children: None,
                });
            }
            continue;
        }
        let rank = boundary[set].len();
        if rank > MAX_RANK {
            continue;
        }
        let mut kept = Vec::<Order>::new();
        let mut a = rest;
        while a != 0 {
            let b = set ^ a;
            if !orders[a].is_empty() && !orders[b].is_empty() {
                let (ra, rb) = (boundary[a].len(), boundary[b].len());
                let (ba, bb) = (bytes(ra), bytes(rb));
                let kernel = 2 * (ba + bb) + bytes(rank);
                if kernel <= cap {
                    let work = local_work(ra, rb, rank) + 250.;
                    for (i, x) in orders[a].iter().enumerate() {
                        for (j, y) in orders[b].iter().enumerate() {
                            let forward = peak(x.peak, y.peak, ba, kernel);
                            let reverse = peak(y.peak, x.peak, bb, kernel);
                            let peak = forward.min(reverse);
                            let cost = x.work + y.work + work;
                            if peak > cap || kept.iter().any(|v| v.peak <= peak && v.work <= cost) {
                                continue;
                            }
                            kept.retain(|v| v.peak < peak || v.work < cost);
                            let children = if forward <= reverse {
                                ((a, i), (b, j))
                            } else {
                                ((b, j), (a, i))
                            };
                            kept.push(Order {
                                work: cost,
                                peak,
                                children: Some(children),
                            });
                        }
                    }
                }
            }
            a = (a - 1) & rest;
        }
        orders[set] = kept;
    }
    orders
}

fn install(
    choice: Choice,
    orders: &[Vec<Order>],
    frontier: &[usize],
    slots: &mut impl Iterator<Item = usize>,
    path: &mut [Pair],
    n: usize,
) -> usize {
    let (set, i) = choice;
    let Some((a, b)) = orders[set][i].children else {
        return frontier[set.trailing_zeros() as usize];
    };
    let left = install(a, orders, frontier, slots, path, n);
    let right = install(b, orders, frontier, slots, path, n);
    let root = slots.next().unwrap();
    path[root - n] = (left, right);
    root
}

fn probe(leaves: &[Leaf], initial: &Plan, cap: usize, width: usize) -> (Plan, usize) {
    let n = leaves.len();
    let path: Vec<_> = initial.merges.iter().map(|m| (m.left, m.right)).collect();
    let edges = Graph::new(leaves).edge_count;
    let mut best = initial.clone();
    let mut priced = 0;
    // Try the incumbent cut set and each possible one-bit restoration.
    for omitted in 0..=initial.cuts.len() {
        let cuts: Vec<_> = initial
            .cuts
            .iter()
            .enumerate()
            .filter_map(|(i, &e)| (i != omitted).then_some(e))
            .collect();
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
        let mut peaks: Vec<_> = axes.iter().map(|a| bytes(a.len())).collect();
        let mut kernels = vec![0; n];
        let mut work = vec![0.; n];
        let mut parents = vec![None; n + path.len()];
        for (i, &(a, b)) in path.iter().enumerate() {
            let boundary = outer(&axes[a], &axes[b]);
            let (ra, rb, r) = (axes[a].len(), axes[b].len(), boundary.len());
            let kernel = 2 * (bytes(ra) + bytes(rb)) + bytes(r);
            kernels.push(kernel);
            work.push(local_work(ra, rb, r));
            peaks.push(peak(peaks[a], peaks[b], bytes(ra), kernel));
            axes.push(boundary);
            parents[a] = Some(n + i);
            parents[b] = Some(n + i);
        }
        if width <= 1 {
            let mut children = path.clone();
            if width == 1 {
                for (i, (a, b)) in children.iter_mut().enumerate() {
                    let kernel = kernels[n + i];
                    let forward = peak(peaks[*a], peaks[*b], bytes(axes[*a].len()), kernel);
                    let reverse = peak(peaks[*b], peaks[*a], bytes(axes[*b].len()), kernel);
                    peaks[n + i] = forward.min(reverse);
                    if reverse < forward {
                        std::mem::swap(a, b)
                    }
                }
            }
            priced += 1;
            if let Some(p) = price(
                leaves,
                &postorder(n, &children),
                edges,
                cuts.len(),
                &cuts,
                best.work,
                cap,
            ) {
                best = p
            }
            continue;
        }
        let mut reserve = vec![0; n + path.len()];
        for (i, &(a, b)) in path.iter().enumerate().rev() {
            reserve[a] = reserve[n + i];
            reserve[b] = reserve[n + i] + bytes(axes[a].len());
        }
        // Repair the largest budget violation first. If all merges fit,
        // concentrate the same search on the most expensive kernel.
        let priority = |id: usize| {
            (
                (kernels[id] + reserve[id]).saturating_sub(cap),
                work[id] as u128,
            )
        };
        let hot = (n..axes.len()).max_by_key(|&id| priority(id)).unwrap();
        let root = parents[hot].unwrap_or(hot);
        let mut frontier = vec![root];
        let mut slots = Vec::new();
        while frontier.len() < width {
            let Some((i, &id)) = frontier
                .iter()
                .enumerate()
                .filter(|(_, id)| **id >= n)
                .max_by_key(|(_, id)| priority(**id))
            else {
                break;
            };
            slots.push(id);
            let (a, b) = path[id - n];
            frontier[i] = a;
            frontier.push(b);
        }
        slots.sort_unstable();
        let orders = region(&frontier, &axes, &peaks, cap.saturating_sub(reserve[root]));
        let full = orders.len() - 1;
        for entry in 0..orders[full].len() {
            let mut children = path.clone();
            let replaced = install(
                (full, entry),
                &orders,
                &frontier,
                &mut slots.iter().copied(),
                &mut children,
                n,
            );
            assert_eq!(replaced, root);
            let candidate = postorder(n, &children);
            priced += 1;
            if let Some(p) = price(leaves, &candidate, edges, cuts.len(), &cuts, best.work, cap) {
                best = p
            }
        }
    }
    (best, priced)
}

pub(super) fn improve(leaves: &[Leaf], base: &Plan, cap: usize, width: usize) -> (Plan, usize) {
    assert!(width <= 1 || (4..=12).contains(&width));
    let mut next = base.clone();
    let mut trials = 0;
    for pass in 1..=6 {
        let (candidate, n) = probe(leaves, &next, cap, width);
        trials += n;
        if candidate.work >= next.work {
            break;
        }
        next = candidate;
        eprintln!(
            "  pass={pass} cuts={} work={:.0}",
            next.cuts.len(),
            next.work
        );
    }
    (next, trials)
}

#[test]
fn local_orders_match_exhaustive_budget_thresholds() {
    // Vary internal edges and external axes independently. A subtree at the
    // boundary can need more temporary storage than its final result.
    fn enumerate(parts: &[(Vec<usize>, usize)], work: f64, done: &mut Vec<(usize, f64)>) {
        if parts.len() == 1 {
            done.push((parts[0].1, work));
            return;
        }
        for a in 0..parts.len() {
            for b in 0..parts.len() {
                if a == b {
                    continue;
                }
                let (la, pa) = &parts[a];
                let (lb, pb) = &parts[b];
                let out = outer(la, lb);
                let (ra, rb, r) = (la.len(), lb.len(), out.len());
                let mut next: Vec<_> = parts
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| *i != a && *i != b)
                    .map(|(_, p)| p.clone())
                    .collect();
                let p = peak(*pa, *pb, bytes(ra), 2 * (bytes(ra) + bytes(rb)) + bytes(r));
                next.push((out, p));
                enumerate(&next, work + local_work(ra, rb, r) + 250., done);
            }
        }
    }
    let axes = vec![
        vec![1, 6, 8, 9],
        vec![2, 4, 6, 7, 10],
        vec![0, 2, 3, 7, 8],
        vec![0, 3, 4, 5, 9, 10],
    ];
    let peaks = [768, 1024, 2048, 1024];
    let unlimited = region(&[0, 1, 2, 3], &axes, &peaks, usize::MAX);
    let mut tradeoff: Vec<_> = unlimited
        .last()
        .unwrap()
        .iter()
        .map(|o| (o.peak, o.work as u64))
        .collect();
    tradeoff.sort_unstable();
    assert_eq!(tradeoff, [(4160, 2198), (4352, 1910)]);
    let mut reference = Vec::new();
    enumerate(
        &axes.iter().cloned().zip(peaks).collect::<Vec<_>>(),
        0.,
        &mut reference,
    );
    let mut caps = reference
        .iter()
        .flat_map(|&(p, _)| [p - 1, p])
        .collect::<Vec<_>>();
    caps.sort_unstable();
    caps.dedup();
    for cap in caps {
        let all = region(&[0, 1, 2, 3], &axes, &peaks, cap);
        let best = all
            .last()
            .unwrap()
            .iter()
            .map(|v| v.work)
            .min_by(f64::total_cmp);
        let expected = reference
            .iter()
            .filter(|(p, _)| *p <= cap)
            .map(|&(_, w)| w)
            .min_by(f64::total_cmp);
        assert_eq!(best, expected, "cap={cap}");
    }
}

#[test]
#[ignore = "compare local time-space alternatives on sliced amplitudes"]
fn local_budget_sweep() {
    use super::super::tests::folded_zero_output;
    use num_complex::Complex64;
    let width = std::env::var("QUANTSIM_REGION_WIDTH")
        .ok()
        .map_or(9, |s| s.parse().unwrap());
    assert!(width <= 1 || (4..=12).contains(&width));
    let planning_only = std::env::var_os("QUANTSIM_BENCH_PLAN_ONLY").is_some();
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
        (
            "sycamore_sampling_53",
            45,
            false,
            256 << 20,
            Complex64::ZERO,
        ),
        ("sycamore_sampling_53", 49, false, 64 << 20, Complex64::ZERO),
        (
            "rewired_butterfly",
            13,
            false,
            256 << 10,
            Complex64::new(-1.6595346086741803e-6, -1.2518103046237516e-6),
        ),
    ] {
        if std::env::var("QUANTSIM_BENCH_STEP")
            .ok()
            .and_then(|s| s.parse::<usize>().ok())
            .is_some_and(|d| d != depth)
        {
            continue;
        }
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
        let base = search_with_cut_limit(&leaves, 20e9, cap, 8)
            .or_else(|| search_with_cut_limit(&leaves, 1e22, cap, 16));
        let Some(base) = base else {
            eprintln!("region {name} depth={depth} cap={cap} no initial tree");
            continue;
        };
        let start = Instant::now();
        let (next, trials) = improve(&leaves, &base, cap, width);
        let elapsed = start.elapsed().as_secs_f64();
        assert!(next.fits(1e22, cap));
        let retained = |p: &Plan| {
            p.merges
                .iter()
                .find(|m| m.cache == Cache::CurrentKey)
                .map_or(0, |m| cache_bytes(m.axes.len()))
        };
        eprintln!(
            "retained base={} local={}",
            retained(&base),
            retained(&next)
        );

        eprintln!("region {name} depth={depth} edit={edit} cap={cap} width={width} priced={trials} cuts={}/{} work={:.0}/{:.0} peak={}/{} extra_s={elapsed:.5}",base.cuts.len(),next.cuts.len(),base.work,next.work,base.peak,next.peak);
        if !planning_only && depth == 45 {
            use super::super::{evaluate, pack_rows, sum_assignments};
            let positions: Vec<_> = next
                .cuts
                .iter()
                .map(|e| base.cuts.iter().position(|b| b == e).unwrap())
                .collect();
            let project = |address: u128| {
                positions
                    .iter()
                    .enumerate()
                    .fold(0, |key, (i, &j)| key | (((address >> j) & 1) << i))
            };
            let packed = |p: &Plan| {
                let mut v = leaves.clone();
                for l in &mut v {
                    pack_rows(l, &p.cuts)
                }
                v
            };
            let old = packed(&base);
            let new = packed(&next);
            let keys = [0u128, 3, 37, 487, 1511, 2047].map(|k| k % (1 << next.cuts.len()));
            let ids: Vec<_> = keys
                .iter()
                .flat_map(|&key| (0..1 << base.cuts.len()).filter(move |&a| project(a) == key))
                .collect();
            let terms = 1usize << (base.cuts.len() - next.cuts.len());
            assert_eq!(ids.len(), terms * keys.len());
            let batch = |leaves: &[Leaf], p: &Plan, ids: &[u128]| {
                let start = Instant::now();
                let values = evaluate::slice_batch(leaves, &p.merges, ids);
                (values, start.elapsed().as_secs_f64())
            };
            let ((a, ta), (b, tb)) = if std::env::var_os("QUANTSIM_REVERSE").is_some() {
                let second = batch(&new, &next, &keys);
                (batch(&old, &base, &ids), second)
            } else {
                (batch(&old, &base, &ids), batch(&new, &next, &keys))
            };
            let mut worst = 0f64;
            for (group, z) in a.chunks_exact(terms).zip(b) {
                let original = sum_assignments(group.to_vec());
                assert!(original.norm() > 0.);
                worst = worst.max((original - z).norm() / original.norm());
            }
            assert!(worst < 1e-10);
            eprintln!("groups depth={depth} edit={edit} cap={cap} groups=6 original_terms={} seconds={ta:.5}/{tb:.5} rel={worst:.3e}",ids.len());
        }
        let mut routes = [("base", &base), ("local", &next)];
        if std::env::var_os("QUANTSIM_REVERSE").is_some() {
            routes.reverse();
        }
        for (label, p) in routes {
            if !planning_only && p.fits(20e9, cap) && p.cuts.len() <= 8 {
                assert_ne!(reference, Complex64::ZERO);
                let start = Instant::now();
                let z = super::super::contract(leaves.clone(), p.clone()) * factor;
                let error = (z - reference).norm() / reference.norm();
                assert!(error < 1e-11);
                eprintln!(
                    "execute {label} {depth} {:.5}s rel={error:.3e}",
                    start.elapsed().as_secs_f64()
                );
            }
        }
    }
}
