use quantsim_core::circuit::Circuit;
use quantsim_core::circuits::load_template;
use quantsim_core::types::{Gate, Operation, QubitPrep};
use rand::{rngs::StdRng, Rng, SeedableRng};

fn op(gate: Gate, wires: &[u32]) -> Operation {
    Operation::new(gate, wires.to_vec(), vec![])
}

fn check_prefixes(circuit: &Circuit, label: &str) {
    for step in 0..=circuit.steps.len() {
        let dense = circuit.run_prefix(step, &Default::default());
        assert!(dense.diagnostics.is_empty(), "{label}, step {step}");
        let expected = &dense.final_probabilities;
        let state = circuit.run_stabilizer_prefix(step).unwrap();

        for wire in 0..circuit.num_qubits {
            let probability: f32 = expected
                .iter()
                .enumerate()
                .filter(|(index, _)| index & (1 << wire) != 0)
                .map(|(_, p)| p)
                .sum();
            let actual = state.probability_one(wire).unwrap();
            assert!(
                (actual - probability).abs() < 1e-5,
                "{label}, step {step}, q{wire}: {actual} vs {probability}"
            );
        }

        // An independent coin flip per wire can pass every marginal and still
        // produce impossible Bell or parity outcomes. Check the full register.
        let shots = 1024;
        let samples = state.sample(shots, 2026);
        assert_eq!(samples.len(), shots as usize);
        let mut counts = vec![0; expected.len()];
        for sample in samples {
            assert!(
                sample < expected.len() as u128,
                "{label}, step {step}, sample {sample}"
            );
            counts[sample as usize] += 1;
        }
        for (outcome, (&count, &probability)) in counts.iter().zip(expected).enumerate() {
            assert_eq!(
                count > 0,
                probability > 1e-6,
                "{label}, step {step}, outcome {outcome}"
            );
            let frequency = count as f32 / shots as f32;
            assert!(
                (frequency - probability).abs() < 0.1,
                "{label}, step {step}, outcome {outcome}: {frequency} vs {probability}"
            );
        }
    }
}

#[test]
fn bundled_circuit_prefixes_match_dense_results() {
    for name in ["bell", "ghz", "plaquette_z_check"] {
        check_prefixes(&load_template(name).unwrap(), name);
    }
}

#[test]
fn preparations_reversed_control_and_phase_interference() {
    use Gate::{SqrtZ, CX, H, X, Y, Z};
    use QubitPrep::{Minus, One, Plus, Zero};

    let mut circuit = Circuit::new(4);
    circuit.initial_preps = [Zero, One, Plus, Minus].map(Some).to_vec();
    circuit.steps = vec![
        vec![op(CX, &[1, 0]), op(H, &[2]), op(H, &[3])],
        vec![op(H, &[0]), op(SqrtZ, &[1])],
        vec![op(SqrtZ, &[0]), op(X, &[2]), op(Y, &[3])],
        vec![op(SqrtZ, &[0]), op(Z, &[1])],
        vec![op(H, &[0])],
    ];
    check_prefixes(&circuit, "phase interference");
    let first = circuit.run_stabilizer_prefix(1).unwrap();
    assert_eq!(first.sample(8, 0), [0b1011; 8]);
    let last = circuit.run_stabilizer_prefix(circuit.steps.len()).unwrap();
    assert_eq!(last.sample(8, 0), [0b0110; 8]);
}

#[test]
fn generated_clifford_circuits_match_dense_results() {
    use Gate::{SqrtZ, CX, H, X, Y, Z};
    let gates = [H, SqrtZ, CX, X, H, Y, CX, Z];
    for seed in 0..12 {
        let mut rng = StdRng::seed_from_u64(seed);
        let mut circuit = Circuit::new(4);
        for _ in 0..20 {
            let gate = gates[rng.gen_range(0..gates.len())].clone();
            let wire = rng.gen_range(0..4);
            let operation = if gate == CX {
                let target = (wire + rng.gen_range(1..4)) % 4;
                op(gate, &[wire, target])
            } else {
                op(gate, &[wire])
            };
            circuit.steps.push(vec![operation]);
        }
        check_prefixes(&circuit, &format!("Clifford seed {seed}"));
    }
}

#[test]
fn sampling_is_seeded_and_preserves_the_state() {
    let circuit = load_template("bell").unwrap();
    let state = circuit.run_stabilizer_prefix(circuit.steps.len()).unwrap();
    let first = state.sample(64, 42);
    assert!(first.contains(&0b00) && first.contains(&0b11));
    assert_eq!(state.probability_one(0), Some(0.5));
    assert_eq!(state.probability_one(1), Some(0.5));
    assert_eq!(first, state.sample(64, 42));
    assert!(state.sample(0, 42).is_empty());
}

#[test]
fn ghz128_has_only_two_joint_outcomes_across_the_full_register() {
    let mut circuit = Circuit::new(128);
    circuit.steps.push(vec![op(Gate::H, &[0])]);
    for target in 1..128 {
        circuit.steps.push(vec![op(Gate::CX, &[0, target])]);
    }
    let state = circuit.run_stabilizer_prefix(circuit.steps.len()).unwrap();
    assert!((0..128).all(|q| state.probability_one(q) == Some(0.5)));
    assert_eq!(state.probability_one(128), None);
    let samples = state.sample(32, 42);
    assert!(samples.iter().all(|&bits| bits == 0 || bits == u128::MAX));
    assert!(samples.contains(&0) && samples.contains(&u128::MAX));
    let amplitudes = state.amplitude_view();
    let half = std::f64::consts::FRAC_1_SQRT_2;
    for index in [0, u128::MAX] {
        assert!((amplitudes.amplitude(index).unwrap() - half).norm() < 1e-15);
    }
    assert_eq!(amplitudes.amplitude(1 << 127).unwrap().norm_sqr(), 0.0);
}

#[test]
fn four_bell_states_and_superdense_decoding_across_50_wires() {
    use Gate::{CX, H, X, Z};

    let high_bit = 1u128 << 49;
    for (phase, parity) in [(false, false), (false, true), (true, false), (true, true)] {
        let mut bell = Circuit::new(50);
        bell.steps = vec![vec![op(H, &[0])], vec![op(CX, &[0, 49])]];
        if phase {
            bell.steps.push(vec![op(Z, &[0])]);
        }
        if parity {
            bell.steps.push(vec![op(X, &[0])]);
        }

        // Z readout reveals the parity flip. X readout reveals the phase flip.
        let mut x_readout = bell.clone();
        x_readout.steps.push(vec![op(H, &[0]), op(H, &[49])]);
        for (basis, circuit, opposite) in [("Z", &bell, parity), ("X", &x_readout, phase)] {
            let state = circuit.run_stabilizer_prefix(circuit.steps.len()).unwrap();
            let label = format!("phase={phase}, parity={parity}, {basis} readout");
            for wire in 0..50 {
                let expected = if wire == 0 || wire == 49 { 0.5 } else { 0.0 };
                assert_eq!(
                    state.probability_one(wire),
                    Some(expected),
                    "{label}, q{wire}"
                );
            }
            let allowed = if opposite {
                [1, high_bit]
            } else {
                [0, high_bit | 1]
            };
            let samples = state.sample(64, 42);
            assert!(samples.iter().all(|s| allowed.contains(s)), "{label}");
            assert!(allowed.iter().all(|s| samples.contains(s)), "{label}");
        }

        bell.steps
            .extend([vec![op(CX, &[0, 49])], vec![op(H, &[0])]]);
        let decoded = bell.run_stabilizer_prefix(bell.steps.len()).unwrap();
        let message = u128::from(phase) | (u128::from(parity) << 49);
        assert_eq!(
            decoded.sample(16, 42),
            [message; 16],
            "phase={phase}, parity={parity}"
        );
    }
}

#[test]
fn ghz256_preserves_high_outcome_bits_and_relative_phase() {
    use num_complex::Complex64;
    use quantsim_core::BasisIndex;

    let mut circuit = Circuit::new(256);
    circuit.steps.push(vec![op(Gate::H, &[255])]);
    for q in 0..255 {
        circuit.steps.push(vec![op(Gate::CX, &[255, q])]);
    }
    circuit.steps.push(vec![op(Gate::SqrtZ, &[255])]);
    let state = circuit.run_stabilizer_prefix(circuit.steps.len()).unwrap();
    let one = BasisIndex::from(1u8);
    let ones = (&one << 256usize) - &one;
    let zero = BasisIndex::default();
    let view = state.amplitude_view();
    let half = std::f64::consts::FRAC_1_SQRT_2;
    assert_eq!(view.basis_slice_wide(), (zero.clone(), one.clone()));
    assert!((view.amplitude_wide(&zero).unwrap() - half).norm() < 1e-15);
    assert!((view.amplitude_wide(&ones).unwrap() - Complex64::I * half).norm() < 1e-15);
    assert_eq!(
        view.amplitude_wide(&(&one << 255usize)),
        Some(Complex64::ZERO)
    );
    assert_eq!(view.amplitude_wide(&(&one << 256usize)), None);
    assert!((0..256).all(|q| state.probability_one(q) == Some(0.5)));
    assert_eq!(state.probability_one(256), None);

    let samples = state.sample_wide(1024, 42);
    assert_eq!(samples.len(), 1024);
    assert!(samples.contains(&zero) && samples.contains(&ones));
    assert!(samples
        .iter()
        .all(|sample| sample == &zero || sample == &ones));
}

#[test]
fn wide_slice_handles_fixed_and_varying_high_bits() {
    use quantsim_core::BasisIndex;

    let mut circuit = Circuit::new(201);
    circuit
        .steps
        .push(vec![op(Gate::X, &[200]), op(Gate::H, &[130])]);
    let state = circuit.run_stabilizer_prefix(1).unwrap();
    let view = state.amplitude_view();
    let fixed = BasisIndex::from(1u8) << 200usize;
    let stride = BasisIndex::from(1u8) << 130usize;
    assert_eq!(view.reference_index_wide(), fixed);
    assert_eq!(view.basis_slice_wide(), (fixed.clone(), stride.clone()));
    assert_eq!(state.probability_one(200), Some(1.0));
    assert_eq!(state.probability_one(130), Some(0.5));
    assert_eq!(view.amplitude(0).unwrap().norm_sqr(), 0.0);
    for index in [&fixed, &(&fixed + stride)] {
        assert!(
            (view.amplitude_wide(index).unwrap().re - std::f64::consts::FRAC_1_SQRT_2).abs()
                < 1e-15
        );
    }
}

#[test]
fn phase_and_readout_cross_packed_word_boundaries() {
    use num_complex::Complex64;
    use quantsim_core::BasisIndex;
    use Gate::{SqrtZ, CX, H, Y, Z};

    let one = BasisIndex::from(1u8);
    let mut circuit = Circuit::new(129);
    circuit.steps = vec![
        vec![op(Y, &[0]), op(H, &[63])],
        vec![op(SqrtZ, &[63])],
        vec![op(CX, &[63, 64])],
        vec![op(CX, &[64, 128])],
        vec![op(Z, &[64])],
    ];

    let state = circuit.run_stabilizer_prefix(circuit.steps.len()).unwrap();
    let view = state.amplitude_view();
    let stride = &one << 63usize;
    let other = &one | &stride | (&one << 64usize) | (&one << 128usize);
    let half = std::f64::consts::FRAC_1_SQRT_2;
    assert_eq!(view.basis_slice_wide(), (one.clone(), stride));
    assert!((view.amplitude_wide(&one).unwrap() - half).norm() < 1e-15);
    assert!((view.amplitude_wide(&other).unwrap() + Complex64::I * half).norm() < 1e-15);
    for wire in 0..129 {
        let expected = match wire {
            0 => 1.0,
            63 | 64 | 128 => 0.5,
            _ => 0.0,
        };
        assert_eq!(state.probability_one(wire), Some(expected));
        assert_eq!(view.probability_one(wire), Some(expected));
    }
    let shots = view.sample_wide(64, 42);
    assert!(shots.contains(&one) && shots.contains(&other));
    assert!(shots.iter().all(|shot| shot == &one || shot == &other));
    assert_eq!(state.sample_wide(64, 42), shots);
}
