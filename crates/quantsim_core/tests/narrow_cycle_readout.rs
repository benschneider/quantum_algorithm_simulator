use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    grouped::GroupedState,
    types::{Gate, Operation, QubitPrep},
    BasisIndex,
};
use rand::{rngs::StdRng, Rng, SeedableRng};

fn circuit(n: usize, order: &[usize]) -> Circuit {
    let mut c = Circuit::new(n);
    c.initial_preps.fill(Some(QubitPrep::Plus));
    for &wire in order.iter().skip(1).step_by(5) {
        c.initial_preps[wire] = Some(QubitPrep::Minus);
    }
    let mut edge = |a: usize, b: usize, turn| {
        c.steps.push(vec![Operation::new(
            Gate::CZPow,
            vec![order[a] as u32, order[b] as u32],
            vec![turn],
        )]);
    };
    for q in 1..order.len() {
        edge(q - 1, q, if q % 3 == 0 { -0.5 } else { 0.5 });
    }
    let span = 2 * (order.len() / 6) + 1;
    let cut = span + 1;
    edge(1, cut, 0.5);
    edge(cut, cut + span, 0.5);
    c.steps.push(
        order
            .iter()
            .skip(1)
            .step_by(2)
            .map(|&q| Operation::new(Gate::H, vec![q as u32], vec![]))
            .collect(),
    );
    c
}

fn automatic(c: &Circuit) -> GroupedState {
    let CompactState::Grouped(state) = c.run_compact_prefix(c.steps.len()).unwrap() else {
        panic!("expected grouped readout")
    };
    state
}

#[test]
fn two_cycles_match_dense_with_reordered_wires_and_spectators() {
    const N: usize = 20;
    for stride in [1, 7] {
        let order: Vec<_> = (0..N)
            .map(|q| q * stride % N)
            .filter(|&q| q != 5 && q != 11)
            .collect();
        let mut c = circuit(N, &order);
        c.initial_preps[11] = Some(QubitPrep::One);
        let actual = automatic(&c);
        let reference = c.run_grouped_prefix(c.steps.len()).unwrap();
        assert!(actual.stored_amplitudes() <= 4);
        assert!(reference.stored_amplitudes() >= 1 << order.len());
        assert_eq!(actual.basis_slice(), reference.basis_slice());
        assert_eq!(actual.basis_slice_wide(), reference.basis_slice_wide());
        assert!((actual.reference_phase() - reference.reference_phase()).norm() < 1e-12);
        for q in 0..N {
            assert_eq!(actual.group_wires(q), reference.group_wires(q));
            assert_eq!(actual.probability_one(q), reference.probability_one(q));
        }
        let mut rng = StdRng::seed_from_u64(31);
        let mut supported = 0;
        for _ in 0..4096 {
            let address = rng.gen_range(0..1u128 << N);
            let a = actual.amplitude(address).unwrap();
            let r = reference.amplitude(address).unwrap();
            if r != Complex64::ZERO {
                supported += 1;
                assert_eq!(
                    [a.re.to_bits(), a.im.to_bits()],
                    [r.re.to_bits(), r.im.to_bits()],
                    "address {address}, stride {stride}"
                );
            } else {
                assert_eq!(a, Complex64::ZERO);
            }
        }
        assert!(supported > 0);
        for seed in [0, 53, 2026, u64::MAX] {
            let expected = reference.sample(257, seed);
            assert_eq!(actual.sample(257, seed), expected);
            assert_eq!(
                actual.sample_wide(257, seed),
                expected
                    .into_iter()
                    .map(BasisIndex::from)
                    .collect::<Vec<_>>()
            );
        }
    }
}

#[test]
fn shot_near_a_rounded_dense_cdf_boundary_keeps_its_address() {
    let c = circuit(20, &(0..20).collect::<Vec<_>>());
    let reference = c
        .run_grouped_prefix(c.steps.len())
        .unwrap()
        .sample(123, 840_303);
    assert_eq!(reference[122], 804_279);
    assert_eq!(automatic(&c).sample(123, 840_303), reference);

    let c = circuit(24, &(0..24).collect::<Vec<_>>());
    // The 67th StdRng draw lies between the integer-mass boundary and the
    // rounded CDF endpoint. Capture the old public dense result so this test
    // does not have to evolve a 256 MiB reference state.
    let actual = automatic(&c);
    assert_eq!(actual.stored_amplitudes(), 0);
    assert_eq!(actual.sample(67, 56_866)[66], 2_903_629);
}
