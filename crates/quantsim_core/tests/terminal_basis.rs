use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::{CliffordDiagonalState, CompactMethod, CompactState},
    types::{Gate, Operation, QubitPrep},
    BasisIndex, ScaledAmplitude,
};

fn push(circuit: &mut Circuit, gate: Gate, wires: &[u32], params: &[f32]) {
    circuit
        .steps
        .push(vec![Operation::new(gate, wires.to_vec(), params.to_vec())]);
}

fn diagonal_readout(circuit: &Circuit, depth: usize) -> CliffordDiagonalState {
    let plan = circuit.plan_compact_prefix(depth).unwrap();
    assert_eq!(plan.method(), CompactMethod::CliffordDiagonal);
    let CompactState::CliffordDiagonal(state) = plan.execute().unwrap() else {
        panic!("expected readout from the Clifford and phase index");
    };
    state
}

fn correlated_prefix() -> Circuit {
    let mut circuit = Circuit::new(16);
    circuit.initial_preps[0] = Some(QubitPrep::Minus);
    circuit.initial_preps[1] = Some(QubitPrep::Plus);
    for q in 2..circuit.num_qubits as u32 {
        push(&mut circuit, Gate::CX, &[1, q], &[]);
    }
    push(&mut circuit, Gate::CZ, &[0, 1], &[]);
    push(&mut circuit, Gate::Rz, &[15], &[-0.625]);
    push(&mut circuit, Gate::CZPow, &[0, 1], &[0.25]);
    circuit
}

#[test]
fn terminal_interference_matches_dense_and_samples_the_joint_distribution() {
    let mut circuit = correlated_prefix();
    let n = circuit.num_qubits;
    // Eight eighth-turns are exactly identity. A rounded phase residue must
    // not move the minimum occupied address onto the cancelled zero branch.
    for _ in 0..8 {
        push(&mut circuit, Gate::ZPow, &[0], &[0.25]);
    }
    push(&mut circuit, Gate::H, &[0], &[]);
    let depth = circuit.steps.len();

    // Appending a gate must preserve the result at the earlier editor step.
    push(&mut circuit, Gate::CCNOT, &[0, 1, 15], &[]);
    assert_ne!(
        circuit.plan_compact_prefix(depth + 1).unwrap().method(),
        CompactMethod::CliffordDiagonal
    );
    let readout = diagonal_readout(&circuit, depth);
    let dense = circuit.run_prefix(depth, &Default::default());
    assert!(dense.diagnostics.is_empty());
    let amplitudes = dense.final_state_vector.unwrap();
    let mut marginals = [0.0; 16];
    for (address, amplitude) in amplitudes.iter().enumerate() {
        let expected = Complex64::new(amplitude.re.into(), amplitude.im.into());
        assert!(
            (readout.amplitude(address as u128).unwrap() - expected).norm() < 1e-6,
            "physical amplitude at {address}"
        );
        for (q, marginal) in marginals.iter_mut().enumerate() {
            if address & (1 << q) != 0 {
                *marginal += expected.norm_sqr();
            }
        }
    }
    for (q, expected) in marginals.into_iter().enumerate() {
        assert!((f64::from(readout.probability_one(q).unwrap()) - expected).abs() < 1e-6);
    }
    // The minus branch cancels at 0. The occupied addresses are 1, 65534, 65535.
    let addresses = [1, (1 << n) - 2, (1 << n) - 1];
    assert_eq!(
        readout.scaled_amplitude_wide(&BasisIndex::ZERO),
        Some(ScaledAmplitude::ZERO)
    );
    assert_eq!(readout.basis_slice_wide(), (1u8.into(), 1u8.into()));
    let first = amplitudes[1];
    let phase = Complex64::new(first.re.into(), first.im.into());
    assert!((readout.reference_phase() - phase / phase.norm()).norm() < 1e-6);
    assert!(readout.probability_one(n).is_none());
    assert!(readout.amplitude(1 << n).is_none());

    let count = 8192;
    for seed in [7, 991] {
        let shots = readout.sample(count, seed);
        let wide = readout.sample_wide(count, seed);
        assert_eq!(shots.len(), count as usize);
        assert_eq!(
            shots
                .iter()
                .copied()
                .map(BasisIndex::from)
                .collect::<Vec<_>>(),
            wide
        );
        let mut observed = [0; 3];
        for address in shots {
            let i = addresses
                .iter()
                .position(|&i| i == address as usize)
                .expect("joint support");
            observed[i] += 1;
        }
        for (i, address) in addresses.iter().copied().enumerate() {
            let expected = f64::from(amplitudes[address].norm_sqr());
            let frequency = f64::from(observed[i]) / f64::from(count);
            assert!(
                (frequency - expected).abs() < 0.025,
                "seed {seed}, outcome {address}"
            );
        }
    }
}

#[test]
fn terminal_one_wire_matrices_keep_their_authored_physical_phase() {
    for (gate, params) in [
        (Gate::X, vec![]),
        (Gate::Y, vec![]),
        (Gate::SqrtX, vec![]),
        (Gate::SqrtY, vec![]),
        (Gate::Rx, vec![-0.875]),
        (Gate::Ry, vec![0.625]),
        (Gate::XPow, vec![0.25]),
        (Gate::YPow, vec![-0.75]),
    ] {
        let mut circuit = correlated_prefix();
        push(&mut circuit, gate.clone(), &[0], &params);
        // This phase is disjoint from the mixer and physically observable on the
        // two copy-register branches. Preserve it even though it was authored later.
        push(&mut circuit, Gate::Rz, &[14], &[0.75]);
        let state = diagonal_readout(&circuit, circuit.steps.len());
        let dense = circuit.run(&Default::default());
        assert!(dense.diagnostics.is_empty());
        let amplitudes = dense.final_state_vector.unwrap();
        for i in [0, 1, 65_534, 65_535] {
            let expected = Complex64::new(amplitudes[i].re.into(), amplitudes[i].im.into());
            assert!(
                (state.amplitude(i as u128).unwrap() - expected).norm() < 1e-6,
                "{gate:?} at {i}"
            );
        }
        let expected = amplitudes[1].norm_sqr() + amplitudes[65535].norm_sqr();
        assert!(
            (state.probability_one(0).unwrap() - expected).abs() < 1e-6,
            "{gate:?} marginal"
        );
    }
}

#[test]
fn successive_gates_on_one_mixed_wire_match_dense_until_a_second_wire_mixes() {
    let mut circuit = correlated_prefix();
    push(&mut circuit, Gate::H, &[0], &[]);
    push(&mut circuit, Gate::Rz, &[0], &[0.75]);
    push(&mut circuit, Gate::SqrtX, &[0], &[]);
    push(&mut circuit, Gate::CZPow, &[1, 11], &[0.375]);
    push(&mut circuit, Gate::Ry, &[0], &[-0.625]);
    let depth = circuit.steps.len();
    let state = diagonal_readout(&circuit, depth);
    let dense = circuit.run(&Default::default());
    assert!(dense.diagnostics.is_empty());
    let amplitudes = dense.final_state_vector.unwrap();
    for i in [0, 1, 65_534, 65_535] {
        let expected = Complex64::new(amplitudes[i].re.into(), amplitudes[i].im.into());
        assert!((state.amplitude(i as u128).unwrap() - expected).norm() < 1e-6);
    }
    push(&mut circuit, Gate::H, &[1], &[]);
    assert_ne!(
        circuit.plan_compact_prefix(depth + 1).unwrap().method(),
        CompactMethod::CliffordDiagonal
    );
}

#[test]
fn terminal_h_on_wide_graph_preserves_phase_and_enforces_neighbor_parity() {
    let n = 141;
    let mut circuit = Circuit::new(n);
    circuit.initial_preps.fill(Some(QubitPrep::Plus));
    circuit.initial_preps[0] = Some(QubitPrep::One);
    for q in 2..n as u32 {
        push(&mut circuit, Gate::CZ, &[q - 1, q], &[]);
    }
    push(&mut circuit, Gate::CZ, &[2, 140], &[]);
    push(&mut circuit, Gate::Rz, &[139], &[0.75]);
    push(&mut circuit, Gate::H, &[1], &[]);
    let state = diagonal_readout(&circuit, circuit.steps.len());

    // Summing over the two input values of q1 gives exactly q1 = q2.
    // The remaining CZ phases come from the cycle on q2..q140.
    assert_eq!(state.basis_slice_wide(), (1u8.into(), 2u8.into()));
    assert!((state.reference_phase() - Complex64::from_polar(1.0, -0.375)).norm() < 1e-13);
    assert_eq!(state.probability_one(0), Some(1.0));
    for q in 1..n {
        assert_eq!(state.probability_one(q), Some(0.5));
    }
    assert!(state
        .amplitude_wide(&(BasisIndex::from(1u8) << n))
        .is_none());
    let all = (BasisIndex::from(1u8) << n) - 1u8;
    let high = BasisIndex::from(1u8) << 140usize;
    let probes = [
        all.clone(),
        all ^ BasisIndex::from(2u8),
        high.clone() | BasisIndex::from(1u8),
        high | BasisIndex::from(31u8),
        0u8.into(),
    ];
    for bits in probes {
        let amplitude = state.scaled_amplitude_wide(&bits).unwrap();
        if !bits.bit(0) || bits.bit(1) != bits.bit(2) {
            assert_eq!(amplitude, ScaledAmplitude::ZERO);
            continue;
        }
        let odd = (3..n as u64)
            .filter(|&q| bits.bit(q - 1) && bits.bit(q))
            .count()
            % 2
            == 1;
        let odd = odd ^ (bits.bit(2) && bits.bit(140));
        let phase = Complex64::from_polar(
            if odd { -1.0 } else { 1.0 },
            if bits.bit(139) { 0.375 } else { -0.375 },
        );
        assert!((amplitude.log2_probability() + 139.0).abs() < 1e-12);
        assert!((amplitude.mantissa() / amplitude.mantissa().norm() - phase).norm() < 1e-13);
    }
    let shots = state.sample_wide(256, 95);
    assert_eq!(shots.len(), 256);
    assert_eq!(shots, state.sample_wide(256, 95));
    assert!(shots.iter().all(|s| s.bit(0) && s.bit(1) == s.bit(2)));
    for q in [1, 140] {
        let ones = shots.iter().filter(|s| s.bit(q)).count();
        assert!((96..=160).contains(&ones));
    }
}

#[test]
fn projection_budget_counts_distinct_controls_incident_on_the_mixed_wire() {
    let mut circuit = Circuit::new(16);
    circuit.initial_preps.fill(Some(QubitPrep::Plus));
    for q in 1..16 {
        push(&mut circuit, Gate::CZ, &[q - 1, q], &[]);
    }
    for q in 1..=8 {
        push(&mut circuit, Gate::CZPow, &[0, q], &[0.125]);
    }
    // This three-wire term repeats two controls. The other phase has no q0 operand.
    push(&mut circuit, Gate::CCZPow, &[1, 0, 8], &[0.25]);
    push(&mut circuit, Gate::CCZPow, &[10, 11, 12], &[0.5]);
    let before_mix = circuit.steps.len();
    push(&mut circuit, Gate::H, &[0], &[]);
    assert_eq!(
        circuit
            .plan_compact_prefix(before_mix + 1)
            .unwrap()
            .method(),
        CompactMethod::CliffordDiagonal
    );
    circuit.steps.insert(
        before_mix,
        vec![Operation::new(Gate::CZPow, vec![9, 0], vec![0.125])],
    );
    assert_ne!(
        circuit
            .plan_compact_prefix(circuit.steps.len())
            .unwrap()
            .method(),
        CompactMethod::CliffordDiagonal
    );
}

#[test]
fn nearly_cancelling_terminal_h_keeps_scaled_phase_below_binary64() {
    let n = 2160;
    let mut circuit = Circuit::new(n);
    circuit.initial_preps.fill(Some(QubitPrep::Plus));
    circuit.initial_preps[0] = Some(QubitPrep::Minus);
    for q in 1..n as u32 {
        push(&mut circuit, Gate::CZ, &[q - 1, q], &[]);
    }
    push(&mut circuit, Gate::CZ, &[1, n as u32 - 1], &[]);
    let angle = 1e-10_f32;
    push(&mut circuit, Gate::Rz, &[0], &[angle]);
    push(&mut circuit, Gate::H, &[0], &[]);
    let state = diagonal_readout(&circuit, circuit.steps.len());

    // At 0, H sums opposite branches with a small relative phase. Algebraically
    // this is -i sin(angle/2) times 2^(-(n-1)/2).
    let expected_log2 = -((n - 1) as f64) + 2.0 * (f64::from(angle) / 2.0).sin().log2();
    let scaled = state.scaled_amplitude_wide(&BasisIndex::ZERO).unwrap();
    assert_eq!(state.amplitude(0), Some(Complex64::ZERO));
    assert!((scaled.log2_probability() - expected_log2).abs() < 1e-10);
    assert!((scaled.mantissa() / scaled.mantissa().norm() + Complex64::I).norm() < 1e-6);
    assert_eq!(state.basis_slice_wide(), (0u8.into(), 1u8.into()));
    assert!((state.reference_phase() + Complex64::I).norm() < 1e-6);
}

#[test]
fn opposite_large_rotations_preserve_the_intervening_phase() {
    for after_first_mixer in [false, true] {
        let mut circuit = correlated_prefix();
        if after_first_mixer {
            push(&mut circuit, Gate::X, &[0], &[]);
        }
        let large = 2.0_f32.powi(80);
        for angle in [large, 1.0, -large] {
            push(&mut circuit, Gate::Rz, &[0], &[angle]);
        }
        push(&mut circuit, Gate::H, &[0], &[]);
        let state = diagonal_readout(&circuit, circuit.steps.len());
        // With the fanout bits zero, q0 was |->. X supplies a minus sign.
        // The spectator Rz supplies exp(i*0.3125) on this branch.
        let sign = if after_first_mixer { -1.0 } else { 1.0 };
        let expected = Complex64::from_polar(1.0, 0.3125)
            * -Complex64::I
            * (sign * 0.5_f64.sin() * std::f64::consts::FRAC_1_SQRT_2);
        assert!((state.amplitude(0).unwrap() - expected).norm() < 1e-13);
    }
}

#[test]
fn invalid_terminal_rotation_reports_the_authored_gate() {
    let mut circuit = correlated_prefix();
    let step = circuit.steps.len();
    push(&mut circuit, Gate::Rx, &[0], &[f32::NAN]);
    let error = circuit
        .run_compact_prefix(step + 1)
        .err()
        .expect("nonfinite rotation must fail validation");
    assert_eq!((error.step, error.op_index), (step, 0));
    assert!(error.message.contains("finite"));
}
