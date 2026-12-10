//! Held-out topology checks for the native distance-split experiment.
use super::super::{contract, tests::folded_zero_output};
use super::{distance_split::improve, memo, relocate};
use crate::circuit::Circuit;
use crate::types::{Gate, Operation};
use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};
use std::time::Instant;

fn shuffled_circuit(n: usize, rounds: usize, seed: u64) -> Circuit {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut c = Circuit::new(n);
    let mut order: Vec<u32> = (0..n as u32).collect();
    for round in 0..=rounds {
        c.steps.push(
            (0..n as u32)
                .map(|q| Operation::new(Gate::Ry, vec![q], vec![rng.gen_range(-2.0..2.0)]))
                .collect(),
        );
        if round == rounds {
            break;
        }
        order.shuffle(&mut rng);
        c.steps.push(
            order
                .chunks_exact(2)
                .map(|pair| Operation::new(Gate::FSim, pair.to_vec(), vec![0.71, 0.23]))
                .collect(),
        );
    }
    c
}

// Direct state-vector evolution using the authored angles widened before
// evaluating sine and cosine. It shares no gate matrices with the block engine.
fn dense_amplitude(c: &Circuit, address: usize) -> num_complex::Complex64 {
    use crate::types::Param;
    use num_complex::Complex64;
    let mut state = vec![Complex64::ZERO; 1 << c.num_qubits];
    state[0] = Complex64::ONE;
    for op in c.steps.iter().flatten() {
        match (&op.id, op.qubits.as_slice(), op.params.as_slice()) {
            (Gate::Ry, [q], [Param::Scalar(angle)]) => {
                let stride = 1usize << q;
                let (s, k) = (0.5 * f64::from(*angle)).sin_cos();
                for span in state.chunks_exact_mut(2 * stride) {
                    let (a, b) = span.split_at_mut(stride);
                    for (x, y) in a.iter_mut().zip(b) {
                        (*x, *y) = (k * *x - s * *y, s * *x + k * *y);
                    }
                }
            }
            (Gate::FSim, [a, b], [Param::Scalar(theta), Param::Scalar(phi)]) => {
                let (a, b) = (1usize << a, 1usize << b);
                let (s, k) = f64::from(*theta).sin_cos();
                let phase = Complex64::from_polar(1., -f64::from(*phi));
                for i in 0..state.len() {
                    if i & (a | b) == 0 {
                        let (v, w) = (state[i | a], state[i | b]);
                        state[i | a] = k * v - Complex64::I * s * w;
                        state[i | b] = k * w - Complex64::I * s * v;
                        state[i | a | b] *= phase;
                    }
                }
            }
            _ => unreachable!(),
        }
    }
    state[address]
}

#[test]
fn projected_orders_replay_serial_cutoffs_and_ties() {
    use super::super::super::plan::{search_priced, Pass};
    let c = shuffled_circuit(18, 8, 2);
    let (leaves, _) = folded_zero_output(&c, c.steps.len());
    for workers in [1, 2, 4] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()
            .unwrap();
        pool.install(|| {
            let read = |pass, budget| {
                search_priced(&leaves, &[0], budget, pass)
                    .ok()
                    .map(|(merges, peak, cost)| {
                        let path: Vec<_> = merges
                            .iter()
                            .map(|m| (m.left, m.right, m.axes.clone(), m.mask, m.cache))
                            .collect();
                        (path, peak, cost)
                    })
            };
            let serial = Pass::Bounded { spent_ns: 0. };
            let projected = Pass::Projected { spent_ns: 0. };
            let (_, _, cost) = read(serial, 1e10).unwrap();
            for budget in [1., cost, cost + 1., 2. * cost, 1e10] {
                assert_eq!(read(serial, budget), read(projected, budget));
            }
        });
    }
}

#[test]
fn singleton_fallback_uses_bounded_blocks_on_a_shuffled_circuit() {
    let c = shuffled_circuit(18, 8, 2);
    let batch = c
        .amplitudes_prefix(c.steps.len(), &[crate::BasisIndex::from(0u32)])
        .unwrap();
    assert_eq!(
        batch.method(),
        crate::core::compact::AmplitudeBatchMethod::Blocks
    );
    assert!((batch.amplitudes()[0] - dense_amplitude(&c, 0)).norm() < 1e-13);
}

#[test]
#[ignore = "measure complete random circuit amplitudes for two bounded contraction orders"]
fn held_out_distance_cost() {
    use super::super::super::evaluate::{calibration, sliced_kernel_work};
    let start = Instant::now();
    let (mac_ns, byte_ns) = calibration();
    let calibration_ns = start.elapsed().as_nanos();
    eprintln!("rates {mac_ns} {byte_ns} {calibration_ns}");
    let workers = rayon::current_num_threads();
    for (width, rounds, seeds) in [
        (14, 5, 12),
        (16, 6, 12),
        (18, 6, 12),
        (16, 8, 12),
        (18, 8, 8),
        (20, 8, 4),
        (18, 10, 4),
    ] {
        for seed in 0..seeds {
            let c = shuffled_circuit(width, rounds, seed);
            let (leaves, factor) = folded_zero_output(&c, c.steps.len());
            let cap = 256 << 10;
            let Some((base, remaining)) = memo::search(&leaves, 500e6, cap) else {
                eprintln!("decline {width} {rounds} {seed}");
                continue;
            };
            let (base, _) = relocate::for_readout(&leaves, base, cap, remaining);
            let now = Instant::now();
            let (next, kind) = if let Some(p) = improve(&leaves, &base, cap, |_| true) {
                (p, "split")
            } else {
                // An equivalent tree with the two operands of its largest
                // product exchanged can read its tensors in a different order.
                let n = leaves.len();
                let mut path: Vec<_> = base.merges.iter().map(|m| (m.left, m.right)).collect();
                let rank = |id: usize| {
                    let axes = if id < n {
                        &leaves[id].axes
                    } else {
                        &base.merges[id - n].axes
                    };
                    axes.iter().filter(|e| !base.cuts.contains(e)).count()
                };
                let Some(i) = (0..path.len())
                    .max_by_key(|&i| rank(path[i].0) + rank(path[i].1) + rank(n + i))
                else {
                    continue;
                };
                path[i] = (path[i].1, path[i].0);
                let edges = leaves.iter().flat_map(|l| l.axes.iter()).max().unwrap() + 1;
                let Some(p) = super::price_tree::<true>(
                    &leaves,
                    &super::postorder(n, &path),
                    edges,
                    base.cuts.len(),
                    &base.cuts,
                    500e6,
                    cap,
                ) else {
                    eprintln!("keep {width} {rounds} {seed}");
                    continue;
                };
                (p, "swap")
            };

            let work = |p: &super::Plan| sliced_kernel_work(&leaves, &p.merges, &p.cuts);
            let a = work(&base);
            let b = work(&next);
            let estimate = |w: &super::super::super::evaluate::KernelWork| {
                mac_ns * w.macs as f64 + byte_ns * w.packed_bytes as f64
            };
            let search_ns = now.elapsed().as_nanos();
            let ratio = (estimate(&b) + search_ns as f64) / estimate(&a);
            let reference = dense_amplitude(&c, 0);
            let grouped = c
                .run_grouped_prefix(c.steps.len())
                .unwrap()
                .amplitude(0)
                .unwrap();
            let lookup = c
                .amplitudes_prefix(c.steps.len(), &[crate::BasisIndex::from(0u32)])
                .unwrap();
            let mut times = [Vec::new(), Vec::new()];
            let mut error: f64 = 0.;
            let mut absolute_error: f64 = 0.;
            for flag in [false, true, true, false, true, false, false, true] {
                let split = flag ^ (seed % 2 == 1);
                let p = if split { &next } else { &base };
                let input = leaves.clone();
                let plan = p.clone();
                let t = Instant::now();
                let value = contract(input, plan) * factor;
                times[usize::from(split)].push(t.elapsed().as_nanos());
                absolute_error = absolute_error.max((value - reference).norm());
                error = error.max((value - reference).norm() / reference.norm().max(1e-12));
                assert!(error < 1e-10, "error {error} at {width}/{seed}");
            }
            eprintln!(
                "comparison {}",
                serde_json::json!({
                    "kind": kind, "width": width, "rounds": rounds, "seed": seed, "workers": workers,
                    "cuts": base.cuts.len(), "reference": [reference.re, reference.im],
                    "relative_error": error, "absolute_error": absolute_error,
                    "search_ns": search_ns, "model_ratio": ratio,
                    "base_ns": times[0], "split_ns": times[1],
                    "public_route": format!("{:?}",lookup.method()),
                    "public_absolute_error": (lookup.amplitudes()[0]-reference).norm(),
                    "public_error": (lookup.amplitudes()[0]-reference).norm()/reference.norm(),
                    "grouped_error": (grouped-reference).norm()/reference.norm(),
                    "base_work": [a.macs,a.packed_bytes,a.large_calls],
                    "split_work": [b.macs,b.packed_bytes,b.large_calls]
                })
            );
        }
    }
}

// Relabelled nearest-neighbor ring, repeated pairings, or fully shuffled pairs.
// The dense reference reads these actual gates for each held-out address.
fn alternate_pairings(circuit: &mut Circuit, seed: u64) {
    if seed % 3 == 2 {
        return;
    }
    let mut wires: Vec<u32> = (0..circuit.num_qubits as u32).collect();
    wires.shuffle(&mut StdRng::seed_from_u64(seed ^ 0xcafe));
    for (round, layer) in circuit.steps.iter_mut().skip(1).step_by(2).enumerate() {
        let shift = if seed % 3 == 0 { round % 2 } else { 0 };
        for (i, op) in layer.iter_mut().enumerate() {
            op.qubits[0] = wires[(2 * i + shift) % wires.len()];
            op.qubits[1] = wires[(2 * i + shift + 1) % wires.len()];
        }
    }
}

#[test]
#[ignore = "compare a fixed-output-first order with public lookups on the held-out fallback cases"]
fn folded_first_lookup() {
    use super::super::super::{evaluate, plan};
    let projected = std::env::var_os("QUANTSIM_FOLDED_FIRST").is_some();
    let families = std::env::var_os("QUANTSIM_ORDER_FAMILIES").is_some();
    let validation = families || std::env::var_os("QUANTSIM_ORDER_VALIDATION").is_some();
    assert!(!validation || (!projected && std::env::var_os("QUANTSIM_SHUFFLED_EXPORT").is_none()));
    let initial: &[(usize, usize, &[u64])] = &[
        (14, 5, &[0, 6][..]),
        (16, 8, &[0, 1, 6, 9, 11]),
        (18, 8, &[0, 2, 4, 7]),
        (20, 8, &[0, 1, 2]),
        (18, 10, &[0, 1, 2, 3]),
    ];
    let stress: &[(usize, usize, &[u64])] = &[
        (16, 6, &[]),
        (16, 10, &[]),
        (16, 14, &[]),
        (18, 6, &[]),
        (18, 12, &[]),
        (18, 16, &[]),
        (20, 6, &[]),
        (20, 10, &[]),
        (20, 14, &[]),
    ];
    for &(width, rounds, seeds) in if families { stress } else { initial } {
        let holdout;
        let seeds = if families {
            holdout = (108..111).collect::<Vec<_>>();
            &holdout[..]
        } else if validation {
            holdout = (80..88).collect::<Vec<_>>();
            &holdout[..]
        } else if std::env::var_os("QUANTSIM_ORDER_HOLDOUT").is_some() {
            holdout = (40..48).collect::<Vec<_>>();
            &holdout[..]
        } else {
            seeds
        };
        for &seed in seeds {
            let mut c = shuffled_circuit(width, rounds, seed);
            if families {
                alternate_pairings(&mut c, seed);
            }
            let mut address = 0;
            if validation {
                // Vary both coupler parameters and read a nonzero output.
                let mut rng = StdRng::seed_from_u64(seed ^ 0xadc0);
                for op in c
                    .steps
                    .iter_mut()
                    .flatten()
                    .filter(|op| op.id == Gate::FSim)
                {
                    op.params[0] = crate::types::Param::Scalar(rng.gen_range(-1.2f32..1.2));
                    op.params[1] = crate::types::Param::Scalar(rng.gen_range(-0.8f32..0.8));
                }
                address = rng.gen_range(1..1usize << width);
            }
            let depth = c.steps.len();
            let start = Instant::now();
            let (route, result) = if projected {
                let budget = 1.15 * crate::core::grouped::estimated_factor_visits(&c, depth);
                let (leaves, factor) = folded_zero_output(&c, depth);
                let setup = plan::estimated_order_ns(leaves.len());
                match plan::search(
                    &leaves,
                    &[0],
                    budget,
                    plan::Pass::Bounded { spent_ns: setup },
                ) {
                    Ok((merges, peak)) => (
                        "ProjectedBlocks".to_string(),
                        Some(factor * evaluate::evaluate(&leaves, &merges, &[0], peak)[0]),
                    ),
                    Err(_) => ("Declined".to_string(), None),
                }
            } else {
                let b = c
                    .amplitudes_prefix(depth, &[crate::BasisIndex::from(address as u32)])
                    .unwrap();
                (format!("{:?}", b.method()), Some(b.amplitudes()[0]))
            };
            let elapsed = start.elapsed().as_nanos();
            let reference = dense_amplitude(&c, address);
            if let Some(dir) = std::env::var_os("QUANTSIM_SHUFFLED_EXPORT") {
                if route == "Compact" {
                    let started = Instant::now();
                    let (leaves, factor) = folded_zero_output(&c, depth);
                    let decision =
                        plan::search(&leaves, &[0], 1e12, plan::Pass::Bounded { spent_ns: 0. });
                    let planning_ns = started.elapsed().as_nanos();
                    let execution = decision.ok().map(|(merges, peak)| {
                        let tick = Instant::now();
                        let z = factor * evaluate::evaluate(&leaves, &merges, &[0], peak)[0];
                        let ns = tick.elapsed().as_nanos();
                        assert!((z - reference).norm() < 1e-10 * reference.norm());
                        (
                            merges.iter().map(|m| (m.left, m.right)).collect::<Vec<_>>(),
                            peak,
                            ns,
                        )
                    });
                    let data = serde_json::json!({
                        "axes": leaves.iter().map(|l| &l.axes).collect::<Vec<_>>(),
                        "values": leaves.iter().map(|l| l.values.iter().map(|z| [z.re,z.im]).collect::<Vec<_>>()).collect::<Vec<_>>(),
                        "factor": [factor.re, factor.im], "cuts": [],
                        "reference": [reference.re, reference.im], "planning_ns": planning_ns,
                        "path": execution.as_ref().map(|r| &r.0), "native": execution.as_ref().map(|r| (r.1,r.2)),
                        "lookup_ns": elapsed, "route": route, "case": [width as u64, rounds as u64, seed]
                    });
                    let file =
                        std::path::PathBuf::from(dir).join(format!("{width}-{rounds}-{seed}.json"));
                    std::fs::write(file, serde_json::to_vec(&data).unwrap()).unwrap();
                }
            }
            let error = result.map(|v| (v - reference).norm() / reference.norm());
            if let Some(value) = result {
                let tolerance = if route == "Compact" { 5e-6 } else { 1e-10 };
                assert!(
                    (value - reference).norm() <= 1e-14 + tolerance * reference.norm(),
                    "{route} at {width} wires, seed {seed}, output {address}"
                );
            }
            eprintln!(
                "lookup {}",
                serde_json::json!({"width":width,"rounds":rounds,"seed":seed,"address":address,"route":route,"ns":elapsed,"relative_error":error,"amplitude":result.map(|v| [v.re,v.im])})
            );
        }
    }
}

#[test]
#[ignore = "cold and repeated public queries on new shuffled and relabelled circuits"]
fn fixed_output_repeat_survey() {
    for (width, rounds, seed) in [
        (18, 8, 232),
        (18, 10, 233),
        (18, 12, 234),
        (20, 8, 235),
        (20, 10, 236),
        (20, 12, 238),
        (22, 6, 239),
    ] {
        let mut c = shuffled_circuit(width, rounds, seed);
        // Two fixed ring circuits plus freshly shuffled partners at the other widths.
        if seed == 232 || seed == 239 {
            alternate_pairings(&mut c, 231);
        }
        let depth = c.steps.len();
        let mask = (1usize << width) - 1;
        let a = ((seed as usize * 7333) & mask) | 1;
        let other = a ^ (1usize << (width - 1));
        let original = c.steps[0][0].params[0].clone();
        for (call, address) in [a, a, other, a, a].into_iter().enumerate() {
            if call == 3 {
                c.steps[0][0].params[0] = crate::types::Param::Scalar(0.375);
            } else if call == 4 {
                c.steps[0][0].params[0] = original.clone();
            }
            let begin = Instant::now();
            let batch = c
                .amplitudes_prefix(depth, &[crate::BasisIndex::from(address as u32)])
                .unwrap();
            let ns = begin.elapsed().as_nanos();
            let actual = batch.amplitudes()[0];
            let reference = dense_amplitude(&c, address);
            let relative = (actual - reference).norm() / reference.norm();
            let route = format!("{:?}", batch.method());
            let tol = if route == "Compact" { 5e-6 } else { 1e-10 };
            assert!((actual - reference).norm() <= 1e-14 + tol * reference.norm());
            eprintln!(
                "repeat {}",
                serde_json::json!({"width":width,"rounds":rounds,"seed":seed,"call":call,"address":address,"route":route,"ns":ns,"relative_error":relative,"amplitude":[actual.re,actual.im]})
            );
        }
    }
}
