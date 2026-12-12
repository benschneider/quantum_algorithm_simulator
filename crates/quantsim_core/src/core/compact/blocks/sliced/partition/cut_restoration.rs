use super::*;
use crate::circuits::load_template;
use std::time::Instant;

// Keep only kernel constraints that the current cut set violates. For each
// replacement edge, three bits describe its presence in left, right, output.
// Two distinct replacements can therefore be checked with a 64-entry table.
struct KernelBound {
    signatures: Vec<usize>,
    allows: [[bool; 8]; 8],
}

fn kernel_bounds(
    leaves: &[Leaf],
    path: &[(usize, usize)],
    fixed: &[usize],
    candidates: &[usize],
    cap: usize,
) -> Option<Vec<KernelBound>> {
    let mut axes: Vec<Vec<_>> = leaves
        .iter()
        .map(|l| {
            l.axes
                .iter()
                .copied()
                .filter(|e| !fixed.contains(e))
                .collect()
        })
        .collect();
    let mut bounds = Vec::new();
    for &(a, b) in path {
        let out = outer(&axes[a], &axes[b]);
        let rows = [&axes[a], &axes[b], &out];
        let ranks = rows.map(|r| r.len());
        if ranks.iter().any(|&r| r > MAX_RANK + 2) {
            return None;
        }
        let sizes = ranks.map(|r| 16usize << r);
        if sizes.iter().sum::<usize>() > cap || ranks.iter().any(|&r| r > MAX_RANK) {
            let signatures = candidates
                .iter()
                .map(|e| {
                    rows.iter()
                        .enumerate()
                        .fold(0, |s, (k, row)| s | ((row.contains(e) as usize) << k))
                })
                .collect();
            let allows = std::array::from_fn(|x| {
                std::array::from_fn(|y| {
                    let reduction =
                        std::array::from_fn::<_, 3, _>(|k| ((x >> k) & 1) + ((y >> k) & 1));
                    (0..3).all(|k| ranks[k] <= MAX_RANK + reduction[k])
                        && (0..3).map(|k| sizes[k] >> reduction[k]).sum::<usize>() <= cap
                })
            });
            bounds.push(KernelBound { signatures, allows });
        }
        axes.push(out);
    }
    Some(bounds)
}

fn fixed_exchange(leaves: &[Leaf], plan: &Plan, cap: usize, pair: bool, filter: bool) -> Plan {
    let path: Vec<_> = plan.merges.iter().map(|m| (m.left, m.right)).collect();
    let candidates: Vec<_> = leaves
        .iter()
        .flat_map(|l| l.axes.iter().copied())
        .filter(|e| !plan.cuts.contains(e))
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    let edges = leaves
        .iter()
        .flat_map(|l| &l.axes)
        .max()
        .map_or(0, |e| e + 1);
    let mut best = plan.clone();
    let mut priced = 0u64;
    let mut total = 0u64;
    let start = Instant::now();
    for i in 0..plan.cuts.len() {
        let first_j = if pair { i + 1 } else { i };
        let last_j = if pair { plan.cuts.len() } else { i + 1 };
        for j in first_j..last_j {
            let fixed: Vec<_> = plan
                .cuts
                .iter()
                .enumerate()
                .filter_map(|(k, &e)| (k != i && k != j).then_some(e))
                .collect();
            let count = candidates.len() as u64;
            total += if pair {
                count * count.saturating_sub(1) / 2
            } else {
                count
            };
            let bounds = if filter {
                let Some(bounds) = kernel_bounds(leaves, &path, &fixed, &candidates, cap) else {
                    continue;
                };
                bounds
            } else {
                Vec::new()
            };
            let mut trial = plan.cuts.clone();
            for (x, &edge) in candidates.iter().enumerate() {
                trial[i] = edge;
                let first_y = if pair { x + 1 } else { x };
                let last_y = if pair { candidates.len() } else { x + 1 };
                for y in first_y..last_y {
                    if bounds
                        .iter()
                        .any(|b| !b.allows[b.signatures[x]][if pair { b.signatures[y] } else { 0 }])
                    {
                        continue;
                    }
                    if pair {
                        trial[j] = candidates[y];
                    }
                    priced += 1;
                    if let Some(p) = price_tree::<true>(
                        leaves,
                        &path,
                        edges,
                        trial.len(),
                        &trial,
                        best.work,
                        cap,
                    ) {
                        best = p;
                    }
                }
            }
        }
    }
    eprintln!("fixed exchange pair={pair} filter={filter} priced={priced}/{total} seconds={:.5} work={:.0} cuts={:?}",start.elapsed().as_secs_f64(),best.work,best.cuts);
    best
}

pub(super) fn probe_exchange(leaves: &[Leaf], original: Plan, cap: usize) -> Plan {
    let Ok(mode) = std::env::var("QUANTSIM_FIXED_EXCHANGE") else {
        return original;
    };
    let (pair, verify) = match mode.as_str() {
        "single" => (false, false),
        "pair" => (true, false),
        "verify" => (false, true),
        "verify-pair" => (true, true),
        _ => panic!("unknown fixed exchange mode {mode}"),
    };
    let best = fixed_exchange(leaves, &original, cap, pair, true);
    if verify {
        let all = fixed_exchange(leaves, &original, cap, pair, false);
        assert_eq!((all.work, all.cuts), (best.work, best.cuts.clone()));
    }
    best
}

#[test]
fn exchange_bound_keeps_every_feasible_single_and_pair() {
    let leaves = [vec![0, 1, 2, 3], vec![1, 2, 3, 4], vec![0, 4, 5], vec![5]].map(|axes| Leaf {
        values: vec![num_complex::Complex64::ONE; 1 << axes.len()],
        axes,
        mask: 0,
    });
    let path = [(0, 1), (2, 3), (4, 5)];
    let edges = [0, 1, 2, 3, 4, 5];
    let mut pruned = 0;
    let mut feasible = 0;
    for cap in (32..=768).step_by(16).flat_map(|limit| [limit - 1, limit]) {
        let bounds = kernel_bounds(&leaves, &path, &[], &edges, cap).unwrap();
        for i in 0..edges.len() {
            for j in i..edges.len() {
                let mut cuts = vec![i];
                if j != i {
                    cuts.push(j);
                }
                let keep = bounds
                    .iter()
                    .all(|b| b.allows[b.signatures[i]][if i == j { 0 } else { b.signatures[j] }]);
                let fits =
                    price_tree::<true>(&leaves, &path, edges.len(), cuts.len(), &cuts, 1e9, cap)
                        .is_some();
                assert!(keep || !fits, "cap={cap} cuts={cuts:?}");
                pruned += usize::from(!keep);
                feasible += usize::from(fits);
            }
        }
    }
    assert!(feasible > 0 && pruned > 0);
}

// Compare replacing a cut by a nearby index against all possible replacements.
fn exchanged(leaves: &[Leaf], mut best: Plan, workspace: usize, local: bool) -> Plan {
    let path: Vec<_> = best.merges.iter().map(|m| (m.left, m.right)).collect();
    let edges = leaves
        .iter()
        .flat_map(|l| &l.axes)
        .max()
        .map_or(0, |e| e + 1);
    let initial = best.cuts.clone();
    for (pos, cut) in initial.into_iter().enumerate() {
        let mut neighbors = std::collections::BTreeSet::new();
        for leaf in leaves {
            if !local || leaf.axes.contains(&cut) {
                neighbors.extend(leaf.axes.iter().copied());
            }
        }
        let mut trial = best.cuts.clone();
        for e in neighbors {
            if best.cuts.contains(&e) {
                continue;
            }
            trial[pos] = e;
            if let Some(p) = price(
                leaves,
                &path,
                edges,
                trial.len(),
                &trial,
                best.work,
                workspace,
            ) {
                best = p;
            }
        }
    }
    best
}

fn restore(leaves: &[Leaf], original: &Plan, workspace: usize, reorder: bool) -> Plan {
    let path: Vec<_> = original.merges.iter().map(|m| (m.left, m.right)).collect();
    let edges = leaves
        .iter()
        .flat_map(|l| &l.axes)
        .max()
        .map_or(0, |e| e + 1);
    let mut best = original.clone();
    for i in 0..original.cuts.len() {
        let mut trial = original.cuts.clone();
        trial.remove(i);
        let axes: Vec<Vec<_>> = leaves
            .iter()
            .map(|l| {
                l.axes
                    .iter()
                    .copied()
                    .filter(|e| !trial.contains(e))
                    .collect()
            })
            .collect();
        let mut path = if reorder {
            refine(axes.clone(), &path)
        } else {
            path.clone()
        };
        for pass in 0..=2 {
            if let Some(p) = price(
                leaves,
                &path,
                edges,
                trial.len(),
                &trial,
                best.work,
                workspace,
            ) {
                best = p;
            }
            if !reorder || pass == 2 {
                break;
            }
            if let Some(next) = window::refine(axes.clone(), &path) {
                path = next;
            } else {
                break;
            }
        }
    }
    best
}

#[test]
#[ignore = "measure native slice restoration"]
fn survey() {
    use super::super::tests::folded_zero_output;
    for (name, depths) in [
        ("sycamore_sampling_53", &[32, 36, 40, 44, 45][..]),
        ("butterfly_scrambler_32", &[4, 6, 8, 10, 12]),
    ] {
        let circuit = load_template(name).unwrap();
        for &depth in depths {
            let (leaves, _) = folded_zero_output(&circuit, depth);
            for kib in [32, 256, 2048, 16384, 49152, 65536] {
                let space = kib << 10;
                let start = Instant::now();
                let Some(original) = search(&leaves, 20e9, space) else {
                    continue;
                };
                let search_s = start.elapsed().as_secs_f64();
                let start = Instant::now();
                let best = restore(&leaves, &original, space, false);
                let exchange = exchanged(&leaves, best.clone(), space, true);
                let extra_s = start.elapsed().as_secs_f64();
                let all = exchanged(&leaves, exchange.clone(), space, false);
                let retimed = Instant::now();
                let ret = restore(&leaves, &original, space, true);
                println!(
                    "retree {name} {depth} {kib} {} {} {} {} {:.4}",
                    original.cuts.len(),
                    ret.cuts.len(),
                    original.work,
                    ret.work,
                    retimed.elapsed().as_secs_f64() * 1000.
                );
                println!(
                    "{name} {depth} {kib} {} {} {} {:.3} {:.3} {:.3} {:.3} {:.3} {:.3} {:.3}",
                    original.cuts.len(),
                    best.cuts.len(),
                    exchange.cuts.len(),
                    original.work,
                    best.work,
                    exchange.work,
                    all.work,
                    search_s * 1000.,
                    extra_s * 1000.,
                    start.elapsed().as_secs_f64() * 1000.
                );
            }
        }
    }
}

#[test]
#[ignore = "time the candidate schedules and verify their complex amplitudes"]
fn contractions() {
    use super::super::{contract, tests::folded_zero_output};
    use num_complex::Complex64;
    for (name, depth, kib) in [
        ("sycamore_sampling_53", 36, 16384),
        ("sycamore_sampling_53", 36, 65536),
        ("sycamore_sampling_53", 44, 49152),
        ("butterfly_scrambler_32", 12, 32),
        ("butterfly_scrambler_32", 12, 256),
    ] {
        let circuit = load_template(name).unwrap();
        let (leaves, factor) = folded_zero_output(&circuit, depth);
        let space = kib << 10;
        let start = Instant::now();
        let old = search(&leaves, 20e9, space).unwrap();
        let t0 = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let local = exchanged(&leaves, old.clone(), space, true);
        let moved = exchanged(&leaves, local, space, false);
        let t1 = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let ret = restore(&leaves, &old, space, true);
        let t2 = start.elapsed().as_secs_f64();
        let reference = if depth == 44 {
            Complex64::new(7.362171150588313e-9, 4.820350349188861e-9)
        } else if name == "sycamore_sampling_53" {
            Complex64::new(-1.2331894451825117e-8, -1.3483932186176834e-9)
        } else {
            let uncut = search(&leaves, 20e9, 64 << 20).unwrap();
            assert!(uncut.cuts.is_empty());
            contract(leaves.clone(), uncut) * factor
        };
        let plans = [old, moved, ret];
        for rep in 0..3 {
            for j in 0..3 {
                let k = (rep + j) % 3;
                let plan = plans[k].clone();
                assert!(plan.fits(20e9, space));
                let inputs = leaves.clone();
                let start = Instant::now();
                let value = contract(inputs, plan) * factor;
                let elapsed = start.elapsed().as_secs_f64();
                let rel = (value - reference).norm() / reference.norm();
                assert!(
                    rel < 1e-10,
                    "{name} depth {depth}: {value} versus {reference}"
                );
                println!(
                    "timed {name} {depth} {kib} {rep} {k} {} {:.4} {:.4} {rel:.5e}",
                    plans[k].cuts.len(),
                    [t0, t1, t2][k] * 1000.,
                    elapsed * 1000.
                );
            }
        }
    }
}

pub(super) fn sweep_circuit(name: &str) -> crate::circuit::Circuit {
    if name == "rewired_butterfly" {
        let mut c = crate::circuits::load_template("butterfly_scrambler_32").unwrap();
        let mut rng = StdRng::seed_from_u64(311);
        let mut permutation = (0..c.num_qubits as u32).collect::<Vec<_>>();
        for step in &mut c.steps {
            if step.iter().all(|op| op.qubits.len() == 2) {
                permutation.shuffle(&mut rng);
                for op in step {
                    for q in &mut op.qubits {
                        *q = permutation[*q as usize];
                    }
                }
            }
        }
        c
    } else {
        crate::circuits::load_template(name).unwrap()
    }
}

#[test]
#[ignore = "measure complete partition searches at tight and ordinary workspace limits"]
fn subtree_order_workspace() {
    use super::super::tests::folded_zero_output;
    use num_complex::Complex64;

    let filter = |key| std::env::var(key).ok().map(|s| s.parse::<usize>().unwrap());
    let step = filter("QUANTSIM_BENCH_STEP");
    let workspace = filter("QUANTSIM_BENCH_BYTES");
    let planning_percent = filter("QUANTSIM_BENCH_PLAN_PERCENT");
    let work_percent = filter("QUANTSIM_BENCH_WORK_PERCENT").unwrap_or(100);
    assert!(work_percent >= 100);
    let discovery_budget = 20e9 * (work_percent as f64 / 100.);
    let fixture = std::env::var("QUANTSIM_BENCH_FIXTURE").ok();
    assert!(planning_percent.is_none_or(|p| p >= 100));
    for (name, depth, caps, verify, reference) in [
        (
            "butterfly_scrambler_32",
            13,
            &[18 << 10, 20 << 10, 24 << 10, 64 << 20][..],
            20 << 10,
            Complex64::new(-3.2756706746183476e-6, -3.5111475755383462e-6),
        ),
        (
            "rewired_butterfly",
            9,
            &[3 << 10, 4 << 10, 8 << 10][..],
            4 << 10,
            Complex64::new(1.1546992682656473e-6, -7.036433784437495e-6),
        ),
        (
            "rewired_butterfly",
            13,
            &[128 << 10, 256 << 10, 512 << 10][..],
            256 << 10,
            Complex64::new(-1.6595346086741803e-6, -1.2518103046237516e-6),
        ),
        (
            "sycamore_sampling_53",
            29,
            &[104 << 10, 112 << 10, 144 << 10][..],
            112 << 10,
            Complex64::new(-7.785833354421274e-9, 3.025253565908174e-9),
        ),
        (
            "sycamore_sampling_53",
            40,
            &[12 << 20, 16 << 20, 20 << 20][..],
            16 << 20,
            Complex64::new(-3.4364072607881587e-9, 7.999040751234787e-9),
        ),
        (
            "sycamore_sampling_53",
            36,
            &[2 << 20, 33 << 16, 37 << 16, 64 << 20][..],
            33 << 16,
            Complex64::new(-1.2331894451825117e-8, -1.3483932186176834e-9),
        ),
        (
            "sycamore_sampling_53",
            44,
            &[64 << 20][..],
            0,
            Complex64::new(7.362171150588313e-9, 4.820350349188861e-9),
        ),
        (
            "sycamore_sampling_53",
            45,
            &[64 << 20][..],
            0,
            Complex64::ZERO,
        ),
        (
            "sycamore_sampling_53",
            49,
            &[64 << 20][..],
            0,
            Complex64::ZERO,
        ),
        (
            "sycamore_sampling_53",
            53,
            &[64 << 20][..],
            0,
            Complex64::ZERO,
        ),
        (
            "sycamore_sampling_53",
            81,
            &[64 << 20][..],
            0,
            Complex64::ZERO,
        ),
    ] {
        if step.is_some_and(|d| depth != d) || fixture.as_deref().is_some_and(|f| name != f) {
            continue;
        }
        let circuit = sweep_circuit(name);
        let (leaves, factor) = folded_zero_output(&circuit, depth);
        let caps = workspace.as_ref().map_or(caps, std::slice::from_ref);
        for &cap in caps {
            let start = Instant::now();
            let candidate = if let Some(percent) = planning_percent {
                let planning_cap = cap.checked_mul(percent).unwrap() / 100;
                partition_search(
                    &leaves,
                    discovery_budget,
                    planning_cap,
                    8,
                    planning_cap,
                    &mut 0.,
                )
            } else {
                partition_plan(&leaves, discovery_budget, cap, 8)
            };
            let edges = leaves
                .iter()
                .flat_map(|l| &l.axes)
                .max()
                .map_or(0, |e| e + 1);
            let plan = candidate.and_then(|(p, remaining)| {
                let search_cost = discovery_budget - remaining;
                at_workspace(&leaves, edges, p, 20e9 - search_cost, cap)
                    .map(|p| probe_exchange(&leaves, p, cap))
            });
            let seconds = start.elapsed().as_secs_f64();
            let cost = plan.as_ref().map(|p| (p.cuts.len(), p.peak, p.work));
            let check = plan
                .filter(|_| {
                    std::env::var_os("QUANTSIM_BENCH_PLAN_ONLY").is_none()
                        && (cap == verify || workspace.is_some() && reference != Complex64::ZERO)
                })
                .map(|p| {
                    assert!(p.fits(20e9, cap));
                    let start = Instant::now();
                    let amplitude = super::super::contract(leaves.clone(), p) * factor;
                    let error = (amplitude - reference).norm() / reference.norm();
                    assert!(error < 1e-12);
                    (start.elapsed().as_secs_f64(), error)
                });
            println!("subtree,{name},{depth},{cap},{seconds},{cost:?},{check:?}");
        }
    }
}
