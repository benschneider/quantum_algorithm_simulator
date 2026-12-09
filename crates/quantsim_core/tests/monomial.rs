use num_complex::Complex64 as C;
use quantsim_core::{
    core::{
        circuit::Circuit,
        compact::AmplitudeBatchMethod as Method,
        types::{Gate, Operation, QubitPrep},
    },
    BasisIndex as B,
};
fn op(g: Gate, w: &[u32], p: &[f32]) -> Operation {
    Operation::new(g, w.to_vec(), p.to_vec())
}
fn add(c: &mut Circuit, g: Gate, w: &[u32], p: &[f32]) {
    c.steps.push(vec![op(g, w, p)]);
}
fn fixture() -> Circuit {
    use Gate::*;
    let mut c = Circuit::new(5);
    c.initial_preps = vec![
        Some(QubitPrep::One),
        Some(QubitPrep::Minus),
        Some(QubitPrep::Plus),
    ];
    c.steps.push(vec![
        op(Ry, &[0], &[0.51]),
        op(H, &[3], &[]),
        op(Rx, &[4], &[1.2]),
    ]);
    for (g, w, p) in [
        (Y, vec![0], vec![]),
        (CX, vec![0, 2], vec![]),
        (CY, vec![1, 3], vec![]),
        (CRz, vec![3, 0], vec![0.9]),
        (CCNOT, vec![4, 3, 2], vec![]),
        (ZPow, vec![2], vec![0.25]),
        (CZPow, vec![4, 1], vec![-0.2]),
        (CCZPow, vec![4, 3, 0], vec![0.75]),
        (Rz, vec![1], vec![-0.7]),
        (X, vec![0], vec![]),
        (Z, vec![3], vec![]),
        (CZ, vec![2, 1], vec![]),
        (CCZ, vec![4, 1, 0], vec![]),
        (SWAP, vec![0, 3], vec![]),
    ] {
        add(&mut c, g, &w, &p);
    }
    c
}

#[test]
fn forward_phase_and_inverse_address_match_all_outputs() {
    let c = fixture();
    let addresses = (0..32u32)
        .rev()
        .chain([7, 3, 7])
        .map(B::from)
        .collect::<Vec<_>>();
    let source = c.run_pauli_sector_prefix(1, 32).unwrap();
    for end in 2..=c.steps.len() {
        let map = c.terminal_monomial_remap(end).unwrap();
        assert_eq!(map.source_depth(), 1);
        let entire = c.run_pauli_sector_prefix(end, 32).unwrap();
        let batch = c.amplitudes_monomial_prefix(end, &addresses).unwrap();
        assert_eq!(batch.method(), Method::TerminalMonomial);
        for (a, v) in addresses.iter().zip(batch.amplitudes()) {
            let (b, p) = map.source_index_and_phase(a).unwrap();
            let expected = entire.amplitude(a).unwrap();
            assert!((source.amplitude(&b).unwrap() * p - expected).norm() < 1e-14);
            assert!((*v - expected).norm() < 1e-14);
        }
        assert!(map.source_index_and_phase(&B::from(32u8)).is_none());
    }
    assert_eq!(
        c.terminal_basis_remap(usize::MAX).unwrap().source_depth(),
        c.steps.len() - 1
    );
}

#[test]
fn wide_y_convention_and_zero_inputs() {
    for width in [1, 64, 128, 129, 257] {
        let q = (width - 1) as u32;
        let mut c = Circuit::new(width);
        add(&mut c, Gate::Y, &[q], &[]);
        let top = B::from(1u8) << q;
        let zero = B::default();
        let map = c.terminal_monomial_remap(1).unwrap();
        assert_eq!(map.source_index_and_phase(&top), Some((zero.clone(), C::I)));
        assert_eq!(
            map.source_index_and_phase(&zero),
            Some((top.clone(), -C::I))
        );
        assert_eq!(
            c.amplitudes_monomial_prefix(1, &[zero, top])
                .unwrap()
                .amplitudes(),
            &[C::ZERO, C::I]
        );
    }
}

#[test]
fn mixed_column_and_overrides_stay_in_prefix() {
    let mut c = fixture();
    c.steps
        .push(vec![op(Gate::Z, &[0], &[]), op(Gate::H, &[1], &[])]);
    add(&mut c, Gate::CY, &[0, 2], &[]);
    let end = c.steps.len();
    assert_eq!(
        c.terminal_monomial_remap(end).unwrap().source_depth(),
        end - 1
    );
    let all = (0..32u32).map(B::from).collect::<Vec<_>>();
    let s = c.run_pauli_sector_prefix(end, 32).unwrap();
    for (a, v) in all.iter().zip(
        c.amplitudes_monomial_prefix(end, &all)
            .unwrap()
            .amplitudes(),
    ) {
        assert!((*v - s.amplitude(a).unwrap()).norm() < 1e-6);
    }
    let matrix = c.registry.eval(&Gate::H, &[], &[0]).unwrap();
    let mut op = op(Gate::Y, &[0], &[]);
    op.matrix = Some(Box::new(matrix));
    c.steps.push(vec![op]);
    assert_eq!(
        c.terminal_monomial_remap(end + 1).unwrap().source_depth(),
        end + 1
    );
}

#[test]
fn invalid_wire_overlap_query_and_empty_batch() {
    let mut c = fixture();
    let d = c.steps.len();
    assert!(c.amplitudes_monomial_prefix(d, &[B::from(32u8)]).is_err());
    c.steps
        .push(vec![op(Gate::Rz, &[0], &[0.3]), op(Gate::Y, &[0], &[])]);
    assert_eq!(c.terminal_monomial_remap(d + 1).err().unwrap().op_index, 1);
    c.steps[d] = vec![op(Gate::CCNOT, &[0, 1, 5], &[])];
    assert_eq!(c.terminal_monomial_remap(d + 1).err().unwrap().step, d);
    assert_eq!(
        c.amplitudes_monomial_prefix(d + 1, &[]).unwrap().method(),
        Method::Empty
    );
}

#[test]
fn parity_tables_match_scalar_walk_across_thresholds() {
    use rand::{rngs::StdRng, Rng, SeedableRng};
    let mut rng = StdRng::seed_from_u64(913);
    for width in [3, 9, 17, 32, 64] {
        let mut c = Circuit::new(width);
        c.initial_preps = vec![Some(QubitPrep::Plus); width];
        for k in 0..75 {
            let a = rng.gen_range(0..width as u32);
            let b = (a + 1) % width as u32;
            let d = (a + 2) % width as u32;
            match k % 9 {
                0 => add(&mut c, Gate::CCZPow, &[a, b, d], &[0.79]),
                1 => add(&mut c, Gate::CY, &[a, d], &[]),
                2 => add(&mut c, Gate::SWAP, &[a, b], &[]),
                3 => add(&mut c, Gate::X, &[a], &[]),
                4 => add(&mut c, Gate::CX, &[d, b], &[]),
                5 => add(&mut c, Gate::Rz, &[a], &[-0.79]),
                6 => add(&mut c, Gate::Y, &[a], &[]),
                7 => add(&mut c, Gate::CRz, &[d, a], &[1.1]),
                _ => add(&mut c, Gate::CZ, &[a, b], &[]),
            }
        }
        add(&mut c, Gate::CY, &[width as u32 - 1, 0], &[]);
        let map = c.terminal_monomial_remap(usize::MAX).unwrap();
        let addr = (0..1025)
            .map(|_| B::from(rng.gen::<u64>() >> (64 - width)))
            .collect::<Vec<_>>();
        let base = std::f64::consts::FRAC_1_SQRT_2.powi(width as i32);
        for n in [63, 64, 127, 256, 1023, 1024, 1025] {
            let values = c
                .amplitudes_monomial_prefix(usize::MAX, &addr[..n])
                .unwrap();
            for (a, v) in addr.iter().zip(values.amplitudes()) {
                let (_, p) = map.source_index_and_phase(a).unwrap();
                assert!((*v / base - p).norm() < 5e-14);
            }
        }
    }
}

#[test]
fn automatic_product_then_controlled_phases_uses_terminal_lookup() {
    let mut c = Circuit::new(18);
    for q in 0..18 {
        add(&mut c, Gate::Ry, &[q], &[0.39 + 0.017 * q as f32]);
    }
    for i in 0..54 {
        let a = i % 18;
        let b = (i + 7) % 18;
        let d = (i + 3) % 18;
        add(&mut c, Gate::CY, &[a, b], &[]);
        add(&mut c, Gate::CCZPow, &[a, b, d], &[0.33]);
    }
    let addr = (0..256u32).map(|i| B::from(i * 791)).collect::<Vec<_>>();
    let auto = c.amplitudes_prefix(usize::MAX, &addr).unwrap();
    assert_eq!(auto.method(), Method::TerminalMonomial);
    let forced = c.amplitudes_monomial_prefix(usize::MAX, &addr).unwrap();
    assert_eq!(auto.amplitudes(), forced.amplitudes());
    add(&mut c, Gate::H, &[0], &[]);
    assert_eq!(
        c.terminal_monomial_remap(usize::MAX)
            .unwrap()
            .source_depth(),
        c.steps.len()
    );
}

#[test]
fn automatic_constrained_paths_after_interleaved_mixing() {
    let mut c = Circuit::new(18);
    for q in 0..6 {
        add(&mut c, Gate::Ry, &[q], &[0.31]);
    }
    for i in 0..54 {
        let a = i % 18;
        let b = (i + 7) % 18;
        let d = (i + 3) % 18;
        add(&mut c, Gate::CY, &[a, b], &[]);
        add(&mut c, Gate::CCZPow, &[a, b, d], &[0.33]);
        if i % 13 == 0 {
            add(&mut c, Gate::H, &[d], &[]);
        }
    }
    add(&mut c, Gate::CX, &[1, 2], &[]);
    add(&mut c, Gate::X, &[0], &[]);
    let addr = (0..32769u32).map(B::from).collect::<Vec<_>>();
    let batch = c.amplitudes_prefix(usize::MAX, &addr).unwrap();
    assert_eq!(batch.method(), Method::ConstrainedPaths);
    let reference = c.run_pauli_sector_prefix(usize::MAX, 1 << 18).unwrap();
    assert!(batch.amplitudes().iter().any(|v| v.norm() > 1e-6));
    for (v, a) in batch.amplitudes().iter().zip(&addr) {
        assert!((*v - reference.amplitude(a).unwrap()).norm() < 1e-13);
    }
}

fn check_readout_against_dense(c: &Circuit) {
    let state = c.monomial_readout_prefix(usize::MAX).unwrap();
    let dense = c.run(&Default::default()).final_state_vector.unwrap();
    let mut marginals = vec![0.; c.num_qubits];
    for (i, value) in dense.iter().enumerate() {
        let expected = C::new(value.re.into(), value.im.into());
        let actual = state.amplitude_wide(&B::from(i)).unwrap();
        assert!((expected - actual).norm() < 4e-7, "address {i}");
        for (q, p) in marginals.iter_mut().enumerate() {
            if i >> q & 1 == 1 {
                *p += expected.norm_sqr();
            }
        }
    }
    for (&actual, expected) in state.wire_probabilities().iter().zip(marginals) {
        assert!((actual - expected).abs() < 8e-7);
    }
    let (first, _) = state.basis_slice_wide();
    let a = state.amplitude_wide(&first).unwrap();
    assert!((a / a.norm() - state.reference_phase()).norm() < 1e-12);
    assert!(state
        .amplitude_wide(&(B::from(1u8) << c.num_qubits))
        .is_none());
    assert!(state.workspace_bytes() >= state.retained_bytes() as u64);
    let limit = state.workspace_bytes();
    assert!(c
        .monomial_readout_with_budget(usize::MAX, limit - 1)
        .is_none());
    assert!(c.monomial_readout_with_budget(usize::MAX, limit).is_some());
}

#[test]
fn certified_permutation_distribution_and_unsupported_handoff() {
    use Gate::*;
    let mut c = Circuit::new(5);
    c.initial_preps = vec![
        Some(QubitPrep::Plus),
        Some(QubitPrep::Plus),
        Some(QubitPrep::One),
    ];
    add(&mut c, Ry, &[3], &[0.416]);
    add(&mut c, CZPow, &[0, 1], &[0.31]);
    // This Toffoli is a genuine permutation: it remains in the amplitude map,
    // while its fair target certifies the unaltered joint distribution.
    add(&mut c, CCNOT, &[2, 3, 0], &[]);
    add(&mut c, CY, &[0, 1], &[]);
    add(&mut c, SWAP, &[0, 4], &[]);
    add(&mut c, CX, &[2, 3], &[]);
    check_readout_against_dense(&c);
    add(&mut c, H, &[4], &[]);
    assert!(c.monomial_readout_prefix(usize::MAX).is_none());

    c.steps.pop();
    add(&mut c, CX, &[4, 0], &[]); // Copying a random bit onto |0> correlates the outputs.
    assert!(c.monomial_readout_prefix(usize::MAX).is_none());
}

#[test]
fn local_handoff_preserves_phases_conditional_shots_and_limits() {
    use Gate::*;
    let mut c = Circuit::new(6);
    c.initial_preps = vec![Some(QubitPrep::Plus); 5];
    add(&mut c, CZ, &[0, 2], &[]);
    add(&mut c, CZPow, &[3, 1], &[0.37]); // Spectator phase must survive the H handoff.
    add(&mut c, CCNOT, &[2, 3, 4], &[]); // This target is still |+>.
    add(&mut c, CX, &[5, 2], &[]); // This control is still |0>.
    add(&mut c, H, &[0], &[]);
    check_readout_against_dense(&c);
    let state = c.monomial_readout_prefix(usize::MAX).unwrap();
    assert!(state.has_interference());
    c.steps.extend([vec![], vec![]]);
    let padded = c.monomial_readout_prefix(usize::MAX).unwrap();
    assert!(padded.has_interference());
    assert_eq!(padded.workspace_bytes(), state.workspace_bytes());
    assert_eq!(padded.wire_probabilities(), state.wire_probabilities());
    let samples = state.sample_wide(128, 19);
    assert_eq!(samples, state.sample_wide(128, 19));
    assert!(samples.iter().all(|i| i.bit(0) == i.bit(2) && !i.bit(5)));
    assert!(samples.iter().any(|i| i.bit(0)) && samples.iter().any(|i| !i.bit(0)));

    let mut fan = Circuit::new(10);
    fan.initial_preps = vec![Some(QubitPrep::Plus); 10];
    for q in 1..10 {
        add(&mut fan, CRz, &[q, 0], &[0.1]);
    }
    assert!(fan.monomial_readout_prefix(usize::MAX).is_some());
    add(&mut fan, H, &[0], &[]);
    assert!(fan.monomial_readout_prefix(usize::MAX).is_none());
}

#[test]
fn two_hadamards_on_a_shared_phase_sample_the_joint_distribution() {
    use Gate::*;
    let mut c = Circuit::new(2);
    c.initial_preps = vec![Some(QubitPrep::Plus); 2];
    c.steps
        .push(vec![op(ZPow, &[0], &[0.5]), op(ZPow, &[1], &[0.5])]);
    add(&mut c, CZ, &[0, 1], &[]);
    add(&mut c, H, &[1], &[]);
    c.steps.push(vec![]);
    add(&mut c, H, &[0], &[]);
    c.steps.push(vec![]);
    check_readout_against_dense(&c);

    // Before decoding the four amplitudes are proportional to (1, i, i, 1).
    // Both marginals are fair; only 00 and 11 have support after the two H gates.
    let state = c.monomial_readout_prefix(usize::MAX).unwrap();
    let shots = state.sample_wide(256, 311);
    assert_eq!(shots, state.sample_wide(256, 311));
    assert!(shots.iter().all(|x| x.bit(0) == x.bit(1)));
    assert!(shots.iter().any(|x| x.bit(0)) && shots.iter().any(|x| !x.bit(0)));
}

#[test]
fn two_hadamards_can_be_conditioned_on_the_same_spectator() {
    use Gate::*;
    let mut c = Circuit::new(4);
    c.initial_preps = vec![Some(QubitPrep::Plus); 4];
    add(&mut c, CZ, &[0, 2], &[]);
    add(&mut c, CZ, &[1, 2], &[]);
    add(&mut c, CZPow, &[2, 3], &[0.25]);
    c.steps.push(vec![op(H, &[1], &[]), op(H, &[0], &[])]);
    check_readout_against_dense(&c);
    let state = c.monomial_readout_prefix(usize::MAX).unwrap();
    assert!(state
        .sample_wide(256, 509)
        .iter()
        .all(|x| { x.bit(0) == x.bit(2) && x.bit(1) == x.bit(2) }));

    // A repeated operand in a single authored step must not be treated as
    // two successive Hadamards that cancel.
    *c.steps.last_mut().unwrap() = vec![op(H, &[1], &[]), op(H, &[1], &[])];
    assert!(c.monomial_readout_prefix(usize::MAX).is_none());
}

#[test]
fn two_hadamards_keep_controlled_phase_and_biased_source_amplitudes() {
    use Gate::*;
    let mut c = Circuit::new(5);
    c.initial_preps = vec![None, None, Some(QubitPrep::Plus), Some(QubitPrep::One)];
    c.steps
        .push(vec![op(Ry, &[1], &[0.91]), op(Rx, &[4], &[-0.42])]);
    add(&mut c, CCZPow, &[3, 1, 4], &[0.77]);
    add(&mut c, CCZPow, &[2, 4, 1], &[-0.25]);
    add(&mut c, ZPow, &[2], &[0.12]);
    add(&mut c, H, &[4], &[]);
    add(&mut c, H, &[1], &[]);
    check_readout_against_dense(&c);

    let mut fan = Circuit::new(12);
    fan.initial_preps = vec![Some(QubitPrep::Plus); 12];
    for q in 1..12 {
        add(&mut fan, CRz, &[0, q], &[0.2]);
    }
    fan.steps.push(vec![op(H, &[0], &[]), op(H, &[1], &[])]);
    assert!(fan.monomial_readout_prefix(usize::MAX).is_none());
}
