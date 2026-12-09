//! Public planner controls for mixed gates on physically relabeled interaction paths.
use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::{
        compact::{CompactMethod, CompactState},
        paired_site::PairedSiteState,
    },
    types::{Gate, Operation, QubitPrep},
    BasisIndex,
};
use rand::{rngs::StdRng, seq::SliceRandom, SeedableRng};
use std::time::Instant;

fn order(n: usize, shuffled: bool) -> Vec<u32> {
    let mut wires: Vec<_> = (0..n as u32).collect();
    if shuffled {
        wires.shuffle(&mut StdRng::seed_from_u64(4321));
    }
    wires
}

#[derive(Copy, Clone, Debug)]
enum Edit {
    Original,
    ChangeGate,
    ReverseControl,
    CloseRing,
}

fn mixed(wires: &[u32], edit: Edit) -> Circuit {
    let n = wires.len();
    let mut c = Circuit::new(n);
    c.initial_preps[wires[1] as usize] = Some(QubitPrep::Minus);
    c.initial_preps[wires[4] as usize] = Some(QubitPrep::One);
    c.steps.push(
        wires
            .iter()
            .enumerate()
            .map(|(i, &q)| {
                Operation::new(
                    if i % 2 == 0 { Gate::Ry } else { Gate::Rx },
                    vec![q],
                    vec![(i + 2) as f32 * 0.19],
                )
            })
            .collect(),
    );
    for parity in 0..2 {
        c.steps.push(
            (parity..n - 1)
                .step_by(2)
                .map(|i| {
                    let (mut a, mut b) = (wires[i], wires[i + 1]);
                    if (i % 4 < 2) ^ (i == 5 && matches!(edit, Edit::ReverseControl)) {
                        std::mem::swap(&mut a, &mut b);
                    }
                    if i == 5 && matches!(edit, Edit::ChangeGate) {
                        Operation::new(Gate::FSim, vec![a, b], vec![0.73, -0.24])
                    } else if i % 3 == 0 {
                        Operation::new(Gate::CRz, vec![a, b], vec![0.31])
                    } else {
                        Operation::new(Gate::CX, vec![a, b], vec![])
                    }
                })
                .collect(),
        );
    }
    if matches!(edit, Edit::CloseRing) {
        c.steps.push(vec![Operation::new(
            Gate::CZ,
            vec![wires[n - 1], wires[0]],
            vec![],
        )]);
    }
    c.steps
        .push(vec![Operation::new(Gate::H, vec![wires[1]], vec![])]);
    c
}

fn route(c: &Circuit) -> PairedSiteState {
    let plan = c.plan_compact_prefix(c.steps.len()).unwrap();
    assert_eq!(plan.method(), CompactMethod::PairedSite);
    assert!(plan.mps_storage().is_some());
    let CompactState::PairedSite(s) = plan.execute().unwrap() else {
        panic!("planned path failed during execution")
    };
    s
}

#[test]
fn edited_ring_and_shuffled_paths_match_dense_at_every_address() {
    for shuffled in [false, true] {
        for edit in [
            Edit::Original,
            Edit::ChangeGate,
            Edit::ReverseControl,
            Edit::CloseRing,
        ] {
            let c = mixed(&order(13, shuffled), edit);
            let state = route(&c);
            let reference = c.run_prefix(c.steps.len(), &Default::default());
            assert!(reference.diagnostics.is_empty());
            let ideal = reference.final_state_vector.unwrap();
            let mut max_delta = 0_f64;
            let mut marginals = vec![0.; 13];
            for (x, z) in ideal.iter().enumerate() {
                max_delta = max_delta.max(
                    (state.amplitude_wide(&x.into()).unwrap()
                        - Complex64::new(z.re.into(), z.im.into()))
                    .norm(),
                );
                for (q, p) in marginals.iter_mut().enumerate() {
                    if (x >> q) & 1 == 1 {
                        *p += f64::from(z.norm_sqr())
                    }
                }
            }
            assert!(
                max_delta < 7e-7,
                "{edit:?} shuffled={shuffled}: error {max_delta}"
            );
            for (p, q) in state
                .computational_readout()
                .probability_one
                .iter()
                .zip(marginals)
            {
                assert!((f64::from(*p) - q).abs() < 2e-6);
            }
            let shots = state.sample_wide(500, 555);
            assert_eq!(shots, state.sample_wide(500, 555));
            for (q, &expected) in state
                .computational_readout()
                .probability_one
                .iter()
                .enumerate()
            {
                let observed =
                    shots.iter().filter(|x| x.bit(q as u64)).count() as f64 / shots.len() as f64;
                assert!((observed - f64::from(expected)).abs() < 0.12);
            }
        }
    }
}

#[test]
fn a_high_degree_edit_rejects_the_pair_chain_and_matches_dense() {
    // Five neighbors can occupy this two-wire site and its two adjacent sites.
    // A single additional distinct neighbor makes that geometry impossible.
    let wires = order(13, true);
    let mut c = mixed(&wires, Edit::Original);
    for neighbor in [2, 6, 7] {
        c.steps.push(vec![Operation::new(
            Gate::CZ,
            vec![wires[4], wires[neighbor]],
            vec![],
        )]);
    }
    assert_eq!(
        c.plan_compact_prefix(c.steps.len()).unwrap().method(),
        CompactMethod::PairedSite
    );
    c.steps.push(vec![Operation::new(
        Gate::CZ,
        vec![wires[4], wires[10]],
        vec![],
    )]);
    let plan = c.plan_compact_prefix(c.steps.len()).unwrap();
    assert_ne!(plan.method(), CompactMethod::PairedSite);
    assert!(plan.mps_storage().is_none());
    let CompactState::Grouped(state) = plan.execute().unwrap() else {
        panic!("expected exact grouped fallback");
    };
    let dense = c
        .run_prefix(c.steps.len(), &Default::default())
        .final_state_vector
        .unwrap();
    for (x, z) in dense.iter().enumerate() {
        let got = state.amplitude_wide(&x.into()).unwrap();
        assert!((got - Complex64::new(z.re.into(), z.im.into())).norm() < 7e-7);
    }
}

fn fanout(wires: &[u32]) -> (Circuit, BasisIndex, BasisIndex) {
    let mut c = Circuit::new(wires.len());
    c.steps
        .push(vec![Operation::new(Gate::Ry, vec![wires[0]], vec![0.73])]);
    for pair in wires.windows(2) {
        c.steps
            .push(vec![Operation::new(Gate::CX, pair.to_vec(), vec![])]);
    }
    let mut mask = BasisIndex::ZERO;
    let mut other = BasisIndex::ZERO;
    let mut flips = Vec::new();
    for (i, &q) in wires.iter().enumerate() {
        let flip = i % 7 == 2 || i % 11 == 0;
        if flip {
            flips.push(Operation::new(Gate::X, vec![q], vec![]));
        }
        mask.set_bit(q.into(), flip);
        other.set_bit(q.into(), !flip);
    }
    c.steps.push(flips);
    (c, mask, other)
}

#[test]
fn wide_fanout_preserves_sparse_physical_addresses_and_seeded_support() {
    for n in [40, 512] {
        for shuffled in [false, true] {
            let (c, zero, one) = fanout(&order(n, shuffled));
            let s = route(&c);
            for (x, expected) in [
                (&zero, (0.73_f64 / 2.).cos()),
                (&one, (0.73_f64 / 2.).sin()),
            ] {
                assert!((s.amplitude_wide(x).unwrap() - expected).norm() < 2e-7);
            }
            assert!(s.amplitude_wide(&BasisIndex::ZERO).unwrap().norm() < 1e-10);
            let shots = s.sample_wide(256, 20261209);
            assert_eq!(shots, s.sample_wide(256, 20261209));
            assert!(shots.iter().all(|x| *x == zero || *x == one));
            let count = shots.iter().filter(|x| **x == one).count();
            assert!((14..53).contains(&count));
        }
    }
}

#[test]
#[ignore = "matched release planner and evolution timings after validating routes"]
fn profile_mixed_path_edits() {
    for n in [40, 512] {
        for shuffled in [false, true] {
            for edit in [Edit::Original, Edit::ChangeGate, Edit::CloseRing] {
                let c = mixed(&order(n, shuffled), edit);
                let mut plan_times = Vec::new();
                let mut evolve_times = Vec::new();
                for _ in 0..7 {
                    let start = Instant::now();
                    let plan = c.plan_compact_prefix(c.steps.len()).unwrap();
                    assert_eq!(plan.method(), CompactMethod::PairedSite);
                    let after = Instant::now();
                    let CompactState::PairedSite(state) = plan.execute().unwrap() else {
                        panic!("failed planned execution")
                    };
                    plan_times.push((after - start).as_secs_f64() * 1e3);
                    evolve_times.push(after.elapsed().as_secs_f64() * 1e3);
                    std::hint::black_box(state);
                }
                plan_times.sort_by(f64::total_cmp);
                evolve_times.sort_by(f64::total_cmp);
                eprintln!(
                    "n={n} shuffled={shuffled} edit={edit:?} plan_ms={:.3} evolve_ms={:.3}",
                    plan_times[3], evolve_times[3]
                );
            }
        }
    }
}
