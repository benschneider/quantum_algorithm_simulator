use num_complex::Complex64;
use quantsim_core::circuit::Circuit;
use quantsim_core::stabilizer::ExactStabilizerAmplitude::{Nonzero, Zero};
use quantsim_core::types::{Gate, Operation, QubitPrep};
use rand::{rngs::StdRng, Rng, SeedableRng};

fn gate(id: Gate, wires: &[u32]) -> Operation {
    Operation::new(id, wires.to_vec(), vec![])
}

#[test]
fn all_indexed_amplitudes_match_dense_up_to_the_reference_phase() {
    let mut rng = StdRng::seed_from_u64(9517);
    for wires in 1..=6 {
        for _ in 0..4 {
            let mut circuit = Circuit::new(wires);
            let preps = [
                QubitPrep::Zero,
                QubitPrep::One,
                QubitPrep::Plus,
                QubitPrep::Minus,
            ];
            for prep in &mut circuit.initial_preps {
                *prep = Some(preps[rng.gen_range(0..preps.len())]);
            }
            let gates = [Gate::H, Gate::SqrtZ, Gate::X, Gate::Y, Gate::Z, Gate::CX];
            for _ in 0..30 {
                let q = rng.gen_range(0..wires as u32);
                let choice = rng.gen_range(0..if wires == 1 { 5 } else { 6 });
                let op = if gates[choice] == Gate::CX {
                    let t = (q + rng.gen_range(1..wires as u32)) % wires as u32;
                    gate(Gate::CX, &[q, t])
                } else {
                    gate(gates[choice].clone(), &[q])
                };
                circuit.steps.push(vec![op]);
            }
            for step in 0..=circuit.steps.len() {
                let dense = circuit.run_prefix(step, &Default::default());
                assert!(dense.diagnostics.is_empty());
                let state = dense.final_state_vector.unwrap();
                let view = circuit
                    .run_stabilizer_prefix(step)
                    .unwrap()
                    .amplitude_view();
                let reference = state.iter().position(|z| z.norm() > 1e-5).unwrap();
                assert_eq!(view.reference_index(), reference as u128);
                let phase = state[reference].conj() / state[reference].norm();
                let (origin, stride) = view.basis_slice();
                assert_eq!(origin, reference as u128);
                for (index, z) in state.iter().enumerate() {
                    let expected = *z * phase;
                    let expected = Complex64::new(expected.re as f64, expected.im as f64);
                    let actual = view.amplitude(index as u128).unwrap();
                    assert!(
                        (actual - expected).norm() < 1e-5,
                        "step {step}, index {index}"
                    );
                    if actual != Complex64::ZERO {
                        assert_eq!((index as u128 - origin) % stride, 0);
                    }
                }
                assert_eq!(view.amplitude(1u128 << wires), None);
            }
        }
    }
}

#[test]
fn imaginary_ghz_and_a_high_bit_slice_are_addressable() {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    for (wires, ones) in [(64, u128::from(u64::MAX)), (128, u128::MAX)] {
        let high = wires as u32 - 1;
        let mut circuit = Circuit::new(wires);
        circuit.initial_preps[3] = Some(QubitPrep::One);
        circuit.steps.push(vec![gate(Gate::H, &[high])]);
        let pole = circuit.run_stabilizer_prefix(0).unwrap().amplitude_view();
        assert_eq!(pole.basis_slice(), (8, 1));
        assert_eq!(pole.amplitude(8), Some(Complex64::ONE));
        let pair = circuit.run_stabilizer_prefix(1).unwrap().amplitude_view();
        assert_eq!(pair.basis_slice(), (8, 1u128 << high));
        for q in 0..high {
            circuit.steps.push(vec![gate(Gate::CX, &[high, q])]);
        }
        circuit.steps.push(vec![gate(Gate::SqrtZ, &[high])]);
        let view = circuit
            .run_stabilizer_prefix(circuit.steps.len())
            .unwrap()
            .amplitude_view();
        assert_eq!(view.basis_slice(), (8, 1));
        assert!((view.amplitude(8).unwrap() - half).norm() < 1e-15);
        assert!((view.amplitude(ones ^ 8).unwrap() - Complex64::I * half).norm() < 1e-15);
        assert_eq!(view.amplitude(ones), Some(Complex64::ZERO));
    }
}

#[test]
fn singleton_support_preserves_wide_lookup_and_seeded_shots() {
    use quantsim_core::BasisIndex;

    let mut circuit = Circuit::new(129);
    circuit.initial_preps[128] = Some(QubitPrep::One);
    circuit.steps.push(vec![gate(Gate::SqrtZ, &[128])]);
    let view = circuit.run_stabilizer_prefix(1).unwrap().amplitude_view();

    let supported = BasisIndex::from(1u8) << 128usize;
    let miss = &supported | BasisIndex::from(1u8);
    let outside = &supported << 1usize;
    let queries = [miss, supported.clone(), outside, supported.clone()];
    let expected = [
        Some(Complex64::ZERO),
        Some(Complex64::ONE),
        None,
        Some(Complex64::ONE),
    ];
    for (query, amplitude) in queries.iter().zip(expected) {
        assert_eq!(view.amplitude_wide(query), amplitude);
    }
    assert_eq!(view.amplitudes_wide(&queries), expected);
    assert_eq!(view.sample_wide(16, 53), vec![supported; 16]);
}

#[test]
fn full_rank_normalization_works_at_64_and_128_wires() {
    for (wires, ones) in [(64, u128::from(u64::MAX)), (128, u128::MAX)] {
        let mut circuit = Circuit::new(wires);
        circuit.initial_preps.fill(Some(QubitPrep::Minus));
        let view = circuit.run_stabilizer_prefix(0).unwrap().amplitude_view();
        let magnitude = 2.0_f64.powi(-(wires as i32) / 2);
        for index in [0, 1, 1 << (wires - 1), ones] {
            let sign = if index.count_ones() % 2 == 0 {
                1.0
            } else {
                -1.0
            };
            assert_eq!(
                view.amplitude(index),
                Some(Complex64::from(sign * magnitude))
            );
        }
    }
}

#[test]
fn exact_lookup_distinguishes_underflow_from_zero_and_invalid_addresses() {
    use quantsim_core::BasisIndex;

    let rank = 2151;
    let mut circuit = Circuit::new(rank + 1);
    circuit.initial_preps[..rank].fill(Some(QubitPrep::Plus));
    circuit.steps = vec![vec![gate(Gate::SqrtZ, &[0]), gate(Gate::Z, &[1])]];
    let view = circuit.run_stabilizer_prefix(1).unwrap().amplitude_view();
    for (address, phase_quarters) in [(0, 0), (1, 1), (2, 2), (3, 3)] {
        assert_eq!(view.amplitude(address), Some(Complex64::ZERO));
        assert_eq!(
            view.exact_amplitude(address),
            Some(Nonzero {
                phase_quarters,
                support_rank: rank
            })
        );
    }
    let one = BasisIndex::from(1u8);
    assert_eq!(view.exact_amplitude_wide(&(&one << rank)), Some(Zero));
    assert_eq!(view.exact_amplitude_wide(&(&one << (rank + 1))), None);
}

#[test]
fn packed_row_reduction_preserves_phase_and_seeded_order_across_words() {
    use quantsim_core::BasisIndex;

    let mut circuit = Circuit::new(129);
    circuit.initial_preps[63] = Some(QubitPrep::One);
    circuit.steps = vec![
        vec![gate(Gate::H, &[0]), gate(Gate::H, &[64])],
        vec![gate(Gate::SqrtZ, &[0]), gate(Gate::SqrtZ, &[64])],
        vec![gate(Gate::CX, &[0, 128])],
        vec![gate(Gate::CX, &[64, 128])],
        vec![gate(Gate::SqrtZ, &[128])],
        vec![gate(Gate::X, &[128])],
    ];
    let view = circuit
        .run_stabilizer_prefix(circuit.steps.len())
        .unwrap()
        .amplitude_view();

    // The two X generators share q128's pivot. Their product preserves
    // the lower parity constraint and the relative minus sign.
    let address = |a: bool, b: bool| {
        (BasisIndex::from(1u8) << 63usize)
            | BasisIndex::from(u8::from(a))
            | (BasisIndex::from(u8::from(b)) << 64usize)
            | (BasisIndex::from(u8::from(!(a ^ b))) << 128usize)
    };
    assert_eq!(view.reference_index_wide(), address(true, false));
    for a in [false, true] {
        for b in [false, true] {
            let expected = if a || b { 0.5 } else { -0.5 };
            assert_eq!(view.amplitude_wide(&address(a, b)), Some(expected.into()));
        }
    }

    let mut rng = StdRng::seed_from_u64(42);
    let expected: Vec<_> = (0..32).map(|_| address(rng.gen(), rng.gen())).collect();
    assert_eq!(view.sample_wide(32, 42), expected);
}

#[test]
fn crowded_columns_keep_the_reference_and_sample_order_after_transpose() {
    use quantsim_core::BasisIndex;

    let mut circuit = Circuit::new(129);
    circuit.initial_preps[..64].fill(Some(QubitPrep::Plus));
    circuit.initial_preps[127] = Some(QubitPrep::One);
    circuit.steps.push(vec![gate(Gate::SqrtZ, &[63])]);
    for control in 0..64 {
        circuit.steps.push(vec![gate(Gate::CX, &[control, 128])]);
    }
    circuit.steps.push(vec![gate(Gate::X, &[128])]);
    let view = circuit
        .run_stabilizer_prefix(circuit.steps.len())
        .unwrap()
        .into_amplitude_view();

    // The final column contains all 64 X generators. The fixed wire forces
    // a nonzero reference, and the complemented parity fixes wire 128.
    let address = |bits: u64| {
        let high = u8::from(bits.count_ones() % 2 == 0);
        BasisIndex::from(bits)
            | (BasisIndex::from(1u8) << 127usize)
            | (BasisIndex::from(high) << 128usize)
    };
    assert_eq!(view.reference_index_wide(), address(1));
    let amplitude = 2.0f64.powi(-32);
    assert_eq!(view.amplitude_wide(&address(0)), Some(amplitude.into()));
    assert_eq!(
        view.amplitude_wide(&address(1 << 63)),
        Some(Complex64::I * amplitude)
    );
    assert_eq!(view.amplitude(1), Some(Complex64::ZERO));

    let mut rng = StdRng::seed_from_u64(42);
    let expected: Vec<_> = (0..16)
        .map(|_| {
            let bits = (0..64).fold(0, |bits, wire| {
                bits | (u64::from(rng.gen::<bool>()) << wire)
            });
            address(bits)
        })
        .collect();
    assert_eq!(view.sample_wide(16, 42), expected);
}

#[cfg(feature = "quadratic-stabilizer-index")]
#[test]
fn quadratic_phase_checks_affine_support_and_seeded_order() {
    use quantsim_core::BasisIndex;

    let mut circuit = Circuit::new(65);
    circuit.initial_preps[..63].fill(Some(QubitPrep::Plus));
    circuit.initial_preps[63] = Some(QubitPrep::One);
    // S on q0 and CZ between q0/q1 make linear and pair phases.
    circuit.steps = vec![
        vec![gate(Gate::SqrtZ, &[0]), gate(Gate::H, &[1])],
        vec![gate(Gate::CX, &[0, 1])],
        vec![gate(Gate::H, &[1])],
    ];
    for control in 0..63 {
        circuit.steps.push(vec![gate(Gate::CX, &[control, 64])]);
    }
    circuit
        .steps
        .extend([vec![gate(Gate::SqrtZ, &[64])], vec![gate(Gate::X, &[64])]]);
    let state = circuit.run_stabilizer_prefix(circuit.steps.len()).unwrap();
    let borrowed = state.amplitude_view();
    let view = state.into_amplitude_view();

    let address = |bits: u64| {
        let odd = bits.count_ones() % 2 != 0;
        BasisIndex::from(bits | (1 << 63)) | (BasisIndex::from(u8::from(!odd)) << 64usize)
    };
    assert_eq!(view.reference_index_wide(), address(1));
    let roots = [Complex64::ONE, Complex64::I, -Complex64::ONE, -Complex64::I];
    let magnitude = (-31.5f64).exp2();
    for bits in [0, 1, 2, 3, 1 << 62, u64::MAX >> 1] {
        let q0 = bits & 1;
        let q1 = (bits >> 1) & 1;
        let phase = (q0 + 2 * q0 * q1 + u64::from(bits.count_ones() % 2) + 2) % 4;
        let outcome = address(bits);
        assert_eq!(
            view.amplitude_wide(&outcome),
            Some(roots[phase as usize] * magnitude)
        );
        assert_eq!(
            view.exact_amplitude_wide(&outcome),
            Some(Nonzero {
                phase_quarters: phase as u8,
                support_rank: 63
            })
        );
        let wrong_parity = &outcome ^ (BasisIndex::from(1u8) << 64usize);
        let wrong_fixed = &outcome ^ (BasisIndex::from(1u8) << 63usize);
        assert_eq!(view.amplitude_wide(&wrong_parity), Some(Complex64::ZERO));
        assert_eq!(view.amplitude_wide(&wrong_fixed), Some(Complex64::ZERO));
    }

    // Include a partial packed panel, parity misses, a duplicate and an
    // invalid address in a large enough dense batch to use Four Russians.
    let mut rng = StdRng::seed_from_u64(421);
    let mut queries: Vec<_> = (0..512).map(|_| address(rng.gen::<u64>() >> 1)).collect();
    queries[1] = &queries[1] ^ (BasisIndex::from(1u8) << 64usize);
    queries[2] = BasisIndex::from(1u8) << 65usize;
    queries[3] = queries[0].clone();
    let exact = view.exact_amplitudes_wide(&queries);
    assert_eq!(exact, borrowed.exact_amplitudes_wide(&queries));
    assert_eq!(view.sample_wide(16, 23), borrowed.sample_wide(16, 23));
    assert_eq!(
        exact,
        queries
            .iter()
            .map(|q| view.exact_amplitude_wide(q))
            .collect::<Vec<_>>()
    );
    assert_eq!(exact[1], Some(Zero));
    assert_eq!(exact[2], None);
    let batch = view.amplitudes_wide(&queries);
    assert_eq!(batch.len(), queries.len());
    let bits = |amplitude: Option<Complex64>| amplitude.map(|a| (a.re.to_bits(), a.im.to_bits()));
    for (query, value) in queries.iter().zip(batch) {
        assert_eq!(bits(value), bits(view.amplitude_wide(query)));
    }

    let mut rng = StdRng::seed_from_u64(23);
    let expected: Vec<_> = (0..16)
        .map(|_| {
            address((0..63).fold(0, |bits, wire| {
                bits | (u64::from(rng.gen::<bool>()) << wire)
            }))
        })
        .collect();
    assert_eq!(view.sample_wide(16, 23), expected);
}
