use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::AmplitudeBatchMethod,
    types::{Gate, Operation, QubitPrep},
    BasisIndex,
};

#[test]
fn exchange_sectors_preserve_all_public_amplitudes() {
    const N: usize = 13;
    let width = 1usize << N;
    let mask = width - 1;
    let odd_wires = 0b0101010101010;
    let three = 0b1000001000001;
    let four = three | (1 << 8);
    for (population, frame) in [(three, 0), (mask ^ three, 0), (four, 0), (four, odd_wires)] {
        let mut circuit = Circuit::new(N);
        let initial = population ^ frame;
        circuit.initial_preps = (0..N)
            .map(|q| (initial & (1 << q) != 0).then_some(QubitPrep::One))
            .collect();

        // Independent forward scatter in the physical basis, using the authored
        // binary32 angles in binary64 and retaining complex phases.
        let mut state = vec![Complex64::ZERO; width];
        state[initial] = Complex64::ONE;
        for round in 0..5 {
            for i in 0..N - 1 {
                let mut a = (5 * i) % N;
                let mut b = (5 * (i + 1)) % N;
                if (i + round) % 2 == 0 {
                    std::mem::swap(&mut a, &mut b);
                }
                let pair = (1usize << a) | (1 << b);
                let flip: Vec<_> = [a, b]
                    .into_iter()
                    .filter(|q| frame & (1 << q) != 0)
                    .map(|q| Operation::new(Gate::X, vec![q as u32], vec![]))
                    .collect();
                let theta = 0.31 + (round + i) as f32 * 0.07;
                let phi = -0.43 - i as f32 * 0.012;
                let phase = 0.12 + a as f32 * 0.015;
                if !flip.is_empty() {
                    circuit.steps.push(flip.clone());
                }
                circuit.steps.push(vec![Operation::new(
                    Gate::FSim,
                    vec![a as u32, b as u32],
                    vec![theta, phi],
                )]);
                if !flip.is_empty() {
                    circuit.steps.push(flip);
                }
                circuit
                    .steps
                    .push(vec![Operation::new(Gate::Rz, vec![a as u32], vec![phase])]);

                let (sin, cos) = f64::from(theta).sin_cos();
                let mut next = vec![Complex64::ZERO; width];
                for (x, z) in state.iter().copied().enumerate() {
                    let local = (x ^ frame) & pair;
                    if local == pair {
                        next[x] += z * Complex64::from_polar(1.0, -f64::from(phi));
                    } else if local == 0 {
                        next[x] += z;
                    } else {
                        next[x] += cos * z;
                        next[x ^ pair] -= Complex64::I * sin * z;
                    }
                }
                for (x, z) in next.iter_mut().enumerate() {
                    let sign = if x & (1 << a) != 0 { 1. } else { -1. };
                    *z *= Complex64::from_polar(1., sign * 0.5 * f64::from(phase));
                }
                state = next;
            }
        }
        let depth = circuit.steps.len();
        let prepared = circuit.prepare_amplitude_prefix(depth).unwrap();
        let words: Vec<_> = (0..width).rev().map(BasisIndex::from).collect();
        let batch = circuit.amplitudes_prefix(depth, &words).unwrap();
        assert_eq!(prepared.method(), AmplitudeBatchMethod::FixedCharge);
        assert_eq!(batch.method(), AmplitudeBatchMethod::FixedCharge);
        assert_eq!(batch.amplitudes().len(), width);
        for (x, (&got, &reference)) in batch.amplitudes().iter().rev().zip(&state).enumerate() {
            assert_eq!(prepared.amplitude(x as u128), Some(got));
            assert!(
                (got - reference).norm() < 3e-15,
                "start {initial:#x}, output {x:#x}: {got} != {reference}"
            );
            if (x ^ frame).count_ones() != population.count_ones() {
                assert_eq!(got, Complex64::ZERO);
            }
        }

        // End with two disjoint suffix components on interleaved high and low
        // wires. Neither their local operand order nor their positions in the
        // original basis agree with a contiguous low-wire prefix.
        circuit.steps.push(vec![
            Operation::new(Gate::H, vec![12], vec![]),
            Operation::new(Gate::H, vec![1], vec![]),
        ]);
        circuit.steps.push(vec![
            Operation::new(Gate::CYPow, vec![12, 3], vec![-0.375]),
            Operation::new(Gate::CRz, vec![1, 8], vec![0.625]),
        ]);
        for wire in [12, 1] {
            let bit = 1 << wire;
            for x in (0..width).filter(|x| x & bit == 0) {
                let (a, b) = (state[x], state[x | bit]);
                state[x] = (a + b) * std::f64::consts::FRAC_1_SQRT_2;
                state[x | bit] = (a - b) * std::f64::consts::FRAC_1_SQRT_2;
            }
        }
        let half_angle = -0.375 * std::f64::consts::FRAC_PI_2;
        let phase = Complex64::from_polar(1., half_angle);
        for x in (0..width).filter(|x| x & (1 << 12) != 0 && x & 8 == 0) {
            let (a, b) = (state[x], state[x | 8]);
            state[x] = phase * (a * half_angle.cos() - b * half_angle.sin());
            state[x | 8] = phase * (a * half_angle.sin() + b * half_angle.cos());
        }
        for (x, z) in state.iter_mut().enumerate() {
            if x & 2 != 0 && x & (1 << 8) != 0 {
                *z *= Complex64::from_polar(1., 0.625);
            }
        }
        let depth = circuit.steps.len();
        let view = circuit.prepare_amplitude_prefix(depth).unwrap();
        assert_eq!(view.method(), AmplitudeBatchMethod::FixedCharge);
        for (x, &expected) in state.iter().enumerate() {
            let actual = view.amplitude(x as u128).unwrap();
            assert!(
                (actual - expected).norm() < 3e-15,
                "suffix amplitude {x}: {actual} vs {expected}"
            );
        }
        // Small batches cover hits, misses and duplicates without selecting a
        // different representation merely because we ask for every address.
        let selected = [0usize, initial, initial ^ (1 << 12), width - 1, initial];
        let queries: Vec<_> = selected.iter().copied().map(BasisIndex::from).collect();
        let batch = circuit.amplitudes_prefix(depth, &queries).unwrap();
        assert_eq!(batch.method(), AmplitudeBatchMethod::FixedCharge);
        for (&x, &got) in selected.iter().zip(batch.amplitudes()) {
            assert_eq!(view.amplitude(x as u128), Some(got));
        }
    }
}

#[test]
fn exchange_across_word_boundary_keeps_particles_and_holes_in_order() {
    const N: usize = 66;
    let all = (1u128 << N) - 1;
    for frame in [0, all] {
        let mut circuit = Circuit::new(N);
        circuit.initial_preps = (0..N)
            .map(|q| ((7 ^ frame) & (1 << q) != 0).then_some(QubitPrep::One))
            .collect();
        // Two spectators stay on q1 and q2; only the third one (or hole)
        // propagates. A single forward sweep has one incoming amplitude per bond.
        let mut incoming = Complex64::ONE;
        let mut prior = 0usize;
        let mut outputs = Vec::new();
        for q in 3..N {
            let angle = 1.47 + (q % 5) as f32 * 0.007;
            let operands = if q % 2 == 1 { [q, prior] } else { [prior, q] };
            circuit.steps.push(vec![Operation::new(
                Gate::FSim,
                operands.map(|i| i as u32).to_vec(),
                vec![angle, 0.0],
            )]);
            let (sin, cos) = f64::from(angle).sin_cos();
            outputs.push((frame ^ (6 | (1 << prior)), incoming * cos));
            incoming *= -Complex64::I * sin;
            prior = q;
        }
        outputs.push((frame ^ (6 | (1 << prior)), incoming));
        // Close three long-range links. These diagonal exchanges rule out a
        // linear-MPS layout and add observable phases to the hole circuit.
        for q in [7u32, 24, 50] {
            let phi = 0.23 + q as f32 * 0.01;
            circuit.steps.push(vec![Operation::new(
                Gate::FSim,
                vec![64, q],
                vec![0.0, phi],
            )]);
            let pair = (1u128 << 64) | (1u128 << q);
            for (word, value) in &mut outputs {
                if *word & pair == pair {
                    *value *= Complex64::from_polar(1.0, -f64::from(phi));
                }
            }
        }
        outputs.push((frame ^ ((1 << 64) | (1 << 65) | 1), Complex64::ZERO));
        let view = circuit
            .prepare_amplitude_prefix(circuit.steps.len())
            .unwrap();
        let words: Vec<_> = outputs.iter().map(|(x, _)| BasisIndex::from(*x)).collect();
        let batch = circuit
            .amplitudes_prefix(circuit.steps.len(), &words)
            .unwrap();
        assert_eq!(view.method(), AmplitudeBatchMethod::FixedCharge);
        assert_eq!(batch.method(), AmplitudeBatchMethod::FixedCharge);
        for ((x, reference), &actual) in outputs.iter().zip(batch.amplitudes()) {
            assert_eq!(view.amplitude(*x), Some(actual));
            assert!((actual - reference).norm() < 2e-15);
        }
    }
}

#[test]
fn suffix_readout_across_128_wires_handles_all_and_scattered_active_bits() {
    const N: usize = 128;
    for complement in [0, u128::MAX] {
        // Move one particle (or hole) once along a path in the 128-wire register.
        let mut circuit = Circuit::new(N);
        circuit.initial_preps = (0..N)
            .map(|q| ((1 ^ complement) & (1 << q) != 0).then_some(QubitPrep::One))
            .collect();
        let mut incoming = Complex64::ONE;
        let mut terms = Vec::new();
        let angle = 1.552f32;
        let (sin, cos) = f64::from(angle).sin_cos();
        let wire = |i: usize| (65 * i) % N;
        for i in 1..N {
            circuit.steps.push(vec![Operation::new(
                Gate::FSim,
                vec![wire(i) as u32, wire(i - 1) as u32],
                vec![angle, 0.],
            )]);
            terms.push((complement ^ (1 << wire(i - 1)), incoming * cos));
            incoming *= -Complex64::I * sin;
        }
        terms.push((complement ^ (1 << wire(N - 1)), incoming));
        // Diagonal chords close long-range loops without redistributing weight.
        for q in [9, 31, 64] {
            let phase = 0.23f32;
            circuit.steps.push(vec![Operation::new(
                Gate::FSim,
                vec![127, q],
                vec![0., phase],
            )]);
            let mask = (1u128 << 127) | (1 << q);
            for (w, z) in &mut terms {
                if *w & mask == mask {
                    *z *= Complex64::from_polar(1., -f64::from(phase));
                }
            }
        }
        let scattered = 1 | (1 << 17) | (1 << 64) | (1 << 127);
        for active in [scattered, u128::MAX] {
            let mut c = circuit.clone();
            c.steps.push(
                (0..N)
                    .filter(|q| active & (1 << q) != 0)
                    .map(|q| Operation::new(Gate::H, vec![q as u32], vec![]))
                    .collect(),
            );
            let words = [
                0,
                u128::MAX,
                complement ^ active,
                complement ^ (1 << 81),
                1 << 127,
            ];
            let queries: Vec<_> = words.map(BasisIndex::from).to_vec();
            let view = c.prepare_amplitude_prefix(c.steps.len()).unwrap();
            let batch = c.amplitudes_prefix(c.steps.len(), &queries).unwrap();
            assert_eq!(view.method(), AmplitudeBatchMethod::FixedCharge);
            assert_eq!(batch.method(), AmplitudeBatchMethod::FixedCharge);
            for (x, &actual) in words.into_iter().zip(batch.amplitudes()) {
                let expected: Complex64 = terms
                    .iter()
                    .filter(|(w, _)| (x ^ w) & !active == 0)
                    .map(|(w, z)| {
                        if (x & w & active).count_ones() % 2 == 0 {
                            *z
                        } else {
                            -*z
                        }
                    })
                    .sum();
                let norm = 2.0f64.powf(-0.5 * f64::from(active.count_ones()));
                assert_eq!(view.amplitude(x), Some(actual));
                assert!(
                    (actual / norm - expected).norm() < 2e-13,
                    "complement {complement:#x}, active {active:#x}, output {x:#x}: {actual} vs {}",
                    expected * norm
                );
            }
        }
    }
}
