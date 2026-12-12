use quantsim_core::{
    circuit::Circuit, circuits::load_template, core::temporal_marginal::TemporalMarginalPlan,
    types::Param,
};
use std::time::Instant;

// Direct Cirq evolution of the 20-wire backwards cone and an independent
// bra/ket contraction. See https://github.com/benschneider/quantum_algorithm_simulator/blob/699a6fb78ee39ffbc8fe538e5e4c6b184b49bbb3/docs/benchmarks/sycamore-sampling/observable_contraction.md.
const BUDGET: u64 = 1 << 20;
const WORK_LIMIT: u64 = 100_000_000;

fn permute(q: u32) -> u32 {
    (17 * q + 5) % 53
}

fn run(c: &Circuit, depth: usize, target: usize, expected: f64) {
    let start = Instant::now();
    let plan = TemporalMarginalPlan::new(c, depth, target, BUDGET, WORK_LIMIT)
        .expect("a bounded temporal cut exists");
    let ready = start.elapsed();
    let p = plan.probability_one();
    let total = start.elapsed();
    assert!(plan.workspace_bytes() <= BUDGET);
    assert!(plan.work() <= WORK_LIMIT);
    assert!(
        (p - expected).abs() < 2e-8,
        "q{target} step {depth}: {p} vs {expected}"
    );
    eprintln!(
        "step {depth} q{target}: split {}, workspace {} bytes, work {}, planning {ready:?}, total {total:?}, P(1) {p:.12}",
        plan.cut_step(), plan.workspace_bytes(), plan.work()
    );
}

#[test]
fn timed_cut_matches_independent_reference_after_gate_and_label_edits() {
    let mut c = load_template("sycamore_sampling_53").unwrap();
    for (depth, p) in [
        (43, 0.4967420814702411),
        (44, 0.4967420814702411),
        (45, 0.5005054438284504),
        (46, 0.5005054438284504),
    ] {
        run(&c, depth, 27, p);
    }
    // The small exact readout at step 43 does not imply the final state fits.
    assert!(TemporalMarginalPlan::new(&c, 81, 52, BUDGET, WORK_LIMIT).is_none());
    let op = &mut c.steps[34][9];
    assert_eq!(op.qubits.as_slice(), [18, 27]);
    let Param::Scalar(theta) = &mut op.params[0];
    *theta += 0.19;
    let edited = 0.49766957619582086;
    run(&c, 43, 27, edited);
    for op in c.steps.iter_mut().flatten() {
        for q in &mut op.qubits {
            *q = permute(*q);
        }
    }
    run(&c, 43, permute(27) as usize, edited);
}

#[test]
#[ignore = "two large exact sliced contractions, run in release mode"]
fn asymmetric_partitions_recover_deep_marginals() {
    use quantsim_core::core::temporal_marginal::TemporalMarginalSearch;

    // Independent Cirq complex128 tensors, contracted with cotengra at
    // step 54. Its diagonal layer preserves both step-53 probabilities.
    let c = load_template("sycamore_sampling_53").unwrap();
    let workspace = 2_u64 << 30;
    let work = 100_000_000_000;
    for (depth, q, expected) in [(53, 28, 0.4998389034732808), (54, 29, 0.5004284667321306)] {
        let search = TemporalMarginalSearch::new(&c, depth).unwrap();
        let readout = search
            .sliced_readout(&[q], workspace, work)
            .expect("the wider partition search should admit this wire");
        assert!(readout.work <= work && readout.workspace_bytes <= workspace);
        assert!((readout.probabilities[0] - expected).abs() < 1e-10);
    }
}
