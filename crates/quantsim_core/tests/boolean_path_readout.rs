use num_complex::{Complex32, Complex64};
use quantsim_core::{
    circuit::Circuit,
    core::compact::{AmplitudeBatchMethod, CompactState},
    types::{Gate, Operation, QubitPrep},
    BasisIndex,
};

fn op(g: Gate, w: &[u32]) -> Operation {
    Operation::new(g, w.to_vec(), vec![])
}

// The first computed bit becomes a control, a data bit is overwritten, and
// the second H layer touches a different set of wires from the first.
fn reversible() -> Circuit {
    let mut c = Circuit::new(11);
    c.initial_preps[1] = Some(QubitPrep::One);
    c.initial_preps[10] = Some(QubitPrep::One);
    c.steps.push((0..5).map(|q| op(Gate::H, &[q])).collect());
    c.steps
        .push(vec![op(Gate::CCNOT, &[0, 1, 6]), op(Gate::H, &[5])]);
    c.steps.push(vec![]);
    for (a, b, t) in [(6, 2, 7), (7, 3, 8), (8, 4, 9), (9, 5, 10), (6, 9, 1)] {
        c.steps.push(vec![op(Gate::CCNOT, &[a, b, t])]);
    }
    c.steps.push(vec![
        op(Gate::X, &[0]),
        op(Gate::CX, &[1, 2]),
        op(Gate::SWAP, &[5, 7]),
    ]);
    c.steps.push(
        [0, 1, 2, 6, 9]
            .into_iter()
            .map(|q| op(Gate::H, &[q]))
            .collect(),
    );
    c.steps.push(vec![op(Gate::CX, &[1, 6]), op(Gate::X, &[9])]);
    c
}

#[test]
fn arbitrary_reversible_middle_matches_dense_and_keeps_seeded_stream() {
    let c = reversible();
    let expected = c.run_readout_prefix(usize::MAX).final_state_vector.unwrap();
    let independent = c.run_grouped_prefix(usize::MAX).unwrap();
    let addresses: Vec<_> = (0..expected.len()).map(BasisIndex::from).collect();
    let mut negative = false;
    for (keys, chunk) in addresses.chunks(16).zip(expected.chunks(16)) {
        let batch = c.amplitudes_prefix(usize::MAX, keys).unwrap();
        assert_eq!(batch.method(), AmplitudeBatchMethod::BooleanPaths);
        for (&z, &want) in batch.amplitudes().iter().zip(chunk) {
            assert!((z - Complex64::new(want.re.into(), want.im.into())).norm() < 2e-7);
            negative |= z.re < 0.;
        }
    }
    assert!(negative);
    let CompactState::Grouped(auto) = c.run_compact_prefix(usize::MAX).unwrap() else {
        panic!("expected the regular grouped sampler");
    };
    for seed in [7, 121, 311] {
        assert_eq!(
            auto.sample_wide(257, seed),
            independent.sample_wide(257, seed)
        );
    }
}

#[test]
fn unsupported_prefix_edits_and_invalid_columns_retain_normal_semantics() {
    let mut c = reversible();
    let query = [0u8.into(), 13u8.into(), 13u8.into()];
    let mut mixing = c.steps.len() - 2;
    let b = c.amplitudes_prefix(mixing, &query).unwrap();
    assert_eq!(b.method(), AmplitudeBatchMethod::BooleanPaths);
    let prefix = c.run_readout_prefix(mixing).final_state_vector.unwrap();
    for (k, z) in [0, 13, 13].iter().zip(b.amplitudes()) {
        assert!((z.re - f64::from(prefix[*k].re)).abs() < 2e-7);
    }
    c.steps.insert(4, vec![op(Gate::H, &[6])]); // then used as a control again
    mixing += 1;
    let b = c.amplitudes_prefix(usize::MAX, &query).unwrap();
    assert_ne!(b.method(), AmplitudeBatchMethod::BooleanPaths);
    let reference = c.run_readout_prefix(usize::MAX).final_state_vector.unwrap();
    for (k, z) in [0, 13, 13].iter().zip(b.amplitudes()) {
        assert!((z.re - f64::from(reference[*k].re)).abs() < 2e-7);
    }
    c.steps[mixing].push(op(Gate::H, &[0]));
    let err = c.amplitudes_prefix(usize::MAX, &query).unwrap_err();
    assert_eq!((err.step, err.op_index), (mixing, 5));
    let mut explicit = reversible();
    explicit.initial_preps.fill(None);
    let mut state = vec![Complex32::ZERO; 2048];
    state[0] = Complex32::I;
    explicit.initial_state = Some(state);
    let batch = explicit.amplitudes_prefix(usize::MAX, &query).unwrap();
    assert_ne!(batch.method(), AmplitudeBatchMethod::BooleanPaths);
    let reference = explicit
        .run_readout_prefix(usize::MAX)
        .final_state_vector
        .unwrap();
    assert!((batch.amplitudes()[1].im - f64::from(reference[13].im)).abs() < 2e-7);
}

#[test]
fn independent_products_remain_on_the_compact_route_with_extra_inputs() {
    let mut c = Circuit::new(24);
    c.steps.push((0..16).map(|q| op(Gate::H, &[q])).collect());
    c.steps.push(
        (0..8)
            .map(|q| op(Gate::CCNOT, &[2 * q, 2 * q + 1, 16 + q]))
            .collect(),
    );
    c.steps.push((0..16).map(|q| op(Gate::H, &[q])).collect());
    assert_eq!(
        c.amplitudes_prefix(usize::MAX, &[0u8.into()])
            .unwrap()
            .method(),
        AmplitudeBatchMethod::Compact
    );
    // Extra independent input branches still leave the interacting factors small.
    c.num_qubits = 27;
    for q in 24..27 {
        c.steps[0].push(op(Gate::H, &[q]));
    }
    assert_ne!(
        c.amplitudes_prefix(usize::MAX, &[0u8.into()])
            .unwrap()
            .method(),
        AmplitudeBatchMethod::BooleanPaths
    );
}

#[test]
fn signed_preparations_and_remapped_wire_127_agree_with_authored_state() {
    let reference = reversible()
        .run_readout_prefix(usize::MAX)
        .final_state_vector
        .unwrap();
    let mut c = reversible();
    c.num_qubits = 128;
    c.initial_preps[1] = Some(QubitPrep::Minus);
    c.steps[0].retain(|op| op.qubits.as_slice() != [1]);
    c.initial_preps[10] = Some(QubitPrep::Minus);
    c.steps[0].push(op(Gate::H, &[10]));
    c.steps.push(vec![op(Gate::SWAP, &[10, 127])]);
    for block in (0..2048).step_by(16) {
        let keys: Vec<_> = (block..block + 16)
            .map(|old: usize| {
                let index = (old as u128 & 1023) | ((old as u128 >> 10) << 127);
                BasisIndex::from(index)
            })
            .collect();
        let batch = c.amplitudes_prefix(usize::MAX, &keys).unwrap();
        assert_eq!(batch.method(), AmplitudeBatchMethod::BooleanPaths);
        for (i, z) in batch.amplitudes().iter().enumerate() {
            assert!((z.re - f64::from(reference[block + i].re)).abs() < 2e-7);
        }
    }
    let missing = c
        .amplitudes_prefix(usize::MAX, &[BasisIndex::from(1u128 << 112)])
        .unwrap();
    assert_eq!(missing.amplitudes(), &[Complex64::ZERO]);
}

#[test]
fn output_constraints_handle_signed_inputs_and_more_than_eighteen_initial_hadamards() {
    let mut c = Circuit::new(13);
    c.initial_preps[3] = Some(QubitPrep::Minus);
    c.initial_preps[11] = Some(QubitPrep::One);
    c.steps.push(
        (0..11)
            .filter(|&q| q != 3)
            .map(|q| op(Gate::H, &[q]))
            .collect(),
    );
    for q in 0..11 {
        let anc = 11 + (q % 2);
        c.steps.push(vec![op(Gate::CCNOT, &[q, (q + 2) % 11, anc])]);
        c.steps.push(vec![op(Gate::CX, &[anc, (q + 1) % 11])]);
    }
    c.steps
        .push(vec![op(Gate::SWAP, &[0, 11]), op(Gate::X, &[4])]);
    c.steps
        .push([0, 2, 4, 6, 8, 10, 12].map(|q| op(Gate::H, &[q])).to_vec());
    let dense = c.run_readout_prefix(usize::MAX).final_state_vector.unwrap();
    let grouped = c.run_grouped_prefix(usize::MAX).unwrap();
    let CompactState::Grouped(automatic) = c.run_compact_prefix(usize::MAX).unwrap() else {
        panic!("expected the grouped sampler");
    };
    assert_eq!(
        grouped.sample_wide(128, 311),
        automatic.sample_wide(128, 311)
    );

    // A product of ten signed spectators forces the same interference problem
    // across the old input bound. The independent dense oracle stays small.
    let mut wide = c.clone();
    wide.num_qubits = 23;
    wide.initial_preps.resize(23, Some(QubitPrep::Minus));
    for k in (0..8192).step_by(67) {
        let signed_key = k | (1 << 22);
        let queries = [signed_key.into(), k.into(), signed_key.into()];
        let small = c.amplitudes_prefix(usize::MAX, &[k.into()]).unwrap();
        let batch = wide.amplitudes_prefix(usize::MAX, &queries).unwrap();
        assert_eq!(small.method(), AmplitudeBatchMethod::BooleanPaths);
        assert_eq!(batch.method(), AmplitudeBatchMethod::BooleanPaths);
        let expected = f64::from(dense[k].re);
        assert!((small.amplitudes()[0].re - expected).abs() < 2e-7);
        for (z, sign) in batch.amplitudes().iter().zip([-1., 1., -1.]) {
            assert!((z.re * 32. - sign * expected).abs() < 2e-7);
            assert_eq!(z.im, 0.);
        }
    }
}
