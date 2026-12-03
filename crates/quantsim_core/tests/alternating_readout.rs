use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::{
        compact::{CompactMethod, CompactState},
        paired_site::{LocalPauliTerm, PairedSiteState, Pauli},
    },
    types::{Gate, Operation, QubitPrep},
    BasisIndex,
};

fn signed(q: usize) -> bool {
    q % 4 == 3 || q == 0
}

fn single(gate: Gate, wire: usize) -> Operation {
    Operation::new(gate, vec![wire as u32], vec![])
}

fn chain(n: usize) -> Circuit {
    let mut c = Circuit::new(n);
    c.steps.push((0..n).map(|q| single(Gate::H, q)).collect());
    c.steps.push(
        (0..n)
            .filter(|&q| signed(q))
            .map(|q| single(Gate::Z, q))
            .collect(),
    );
    for q in 0..n - 1 {
        let weight = q % 3 + 1;
        for _ in 0..if weight == 2 { 2 } else { 1 } {
            c.steps.push(vec![Operation::new(
                Gate::CZPow,
                vec![q as u32 + 1, q as u32],
                vec![if weight == 3 { -0.5 } else { 0.5 }],
            )]);
        }
    }
    c.steps
        .push((1..n).step_by(2).map(|q| single(Gate::H, q)).collect());
    c
}

fn paired(c: &Circuit, depth: usize) -> PairedSiteState {
    let plan = c.plan_compact_prefix(depth).unwrap();
    assert_eq!(plan.method(), CompactMethod::PairedSite);
    let CompactState::PairedSite(state) = plan.execute().unwrap() else {
        panic!("expected paired-site state")
    };
    state
}

#[test]
fn automatic_signed_chain_preserves_mps_outputs_and_observables() {
    let n = 12;
    let mut c = chain(n);
    let depth = c.steps.len();
    // The trailing identity leaves the physics unchanged and exercises the ordinary MPS readout.
    c.steps
        .push(vec![Operation::new(Gate::Ry, vec![2], vec![0.0])]);
    let fast = paired(&c, depth);
    let mps = paired(&c, depth + 1);
    assert!(fast.uses_two_weight_readout());
    assert!(!mps.uses_two_weight_readout());
    assert!(!paired(&c, depth - 1).uses_two_weight_readout());

    let dense = c.run_prefix(depth, &Default::default());
    assert!(dense.diagnostics.is_empty());
    let dense = dense.final_state_vector.unwrap();
    for (x, z) in dense.iter().enumerate() {
        let actual = fast.amplitude_wide(&x.into()).unwrap();
        assert!((actual - Complex64::new(z.re.into(), z.im.into())).norm() < 1e-7);
        assert!((actual - mps.amplitude_wide(&x.into()).unwrap()).norm() < 1e-12);
    }
    for seed in [42, 53, 314159] {
        let expected = mps.sample_wide(256, seed);
        for count in [0, 1, 4, 10, 11, 16, 256] {
            assert_eq!(fast.sample_wide(count, seed), expected[..count as usize]);
        }
    }
    let readout = fast.computational_readout();
    let previous = mps.computational_readout();
    assert_eq!(readout.window, previous.window);
    assert!((readout.reference_phase - previous.reference_phase).norm() < 1e-12);
    for (q, p) in readout.probability_one.iter().enumerate() {
        let exact: f64 = dense
            .iter()
            .enumerate()
            .filter(|(x, _)| x >> q & 1 == 1)
            .map(|(_, z)| f64::from(z.norm_sqr()))
            .sum();
        assert!((f64::from(*p) - exact).abs() < 1e-6);
    }
    let terms = [
        LocalPauliTerm::One(7, Pauli::Z),
        LocalPauliTerm::Two(1, Pauli::Y, 2, Pauli::X),
    ];
    let plan = mps.local_expectation_plan(&terms).unwrap();
    let previous = mps.local_expectations(&plan).unwrap();
    for (a, b) in fast
        .local_expectations(&plan)
        .unwrap()
        .into_iter()
        .zip(previous)
    {
        assert!((a - b).abs() < 1e-12);
    }
}

#[test]
fn eligibility_follows_phase_edges_and_terminal_targets() {
    let n = 12;
    let mut c = chain(n);
    c.steps.drain(..2);
    for q in 0..n {
        c.initial_preps[q] = Some(if signed(q) {
            QubitPrep::Minus
        } else {
            QubitPrep::Plus
        });
    }
    let last = c.steps.len() - 1;
    c.steps[..last].reverse();
    let right = c.steps[last].split_off(3);
    c.steps.push(right);
    let depth = c.steps.len();
    assert!(paired(&c, depth).uses_two_weight_readout());
    assert!(!paired(&c, depth - 1).uses_two_weight_readout());

    // A cross edge remains local to adjacent paired sites, so MPS still applies.
    c.steps.insert(
        last,
        vec![Operation::new(Gate::CZPow, vec![0, 2], vec![0.5])],
    );
    assert!(!paired(&c, depth + 1).uses_two_weight_readout());
}

#[test]
fn wide_amplitudes_and_mps_draws_reach_the_highest_pair() {
    let n = 132;
    let mut c = chain(n);
    let fast = paired(&c, c.steps.len());
    assert!(fast.uses_two_weight_readout());
    let mut word = BasisIndex::ZERO;
    for q in (1..n).step_by(2).filter(|&q| signed(q)) {
        word.set_bit(q as u64, true);
    }
    // All even inputs are zero, so each odd output is its preparation sign.
    assert!(word.bit(131));
    assert_eq!(
        fast.amplitude_wide(&word),
        Some(Complex64::new(2f64.powi(-33), 0.0))
    );
    word.set_bit(131, false);
    assert_eq!(fast.amplitude_wide(&word), Some(Complex64::ZERO));
    word.set_bit(132, true);
    assert_eq!(fast.amplitude_wide(&word), None);
    c.steps
        .push(vec![Operation::new(Gate::Ry, vec![130], vec![0.0])]);
    let mps = paired(&c, c.steps.len());
    assert!(!mps.uses_two_weight_readout());
    let samples = fast.sample_wide(256, 53);
    assert_eq!(samples, mps.sample_wide(256, 53));
    assert!(samples.iter().any(|word| word.bit(131)));
    assert!(samples.iter().any(|word| !word.bit(131)));
}
