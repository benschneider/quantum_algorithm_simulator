use quantsim_core::{
    circuit::Circuit,
    circuits,
    core::{compact::CompactState, schmidt::cut_readout},
    mps_ladder::CutOrder::{PairedColumns, WireOrder},
    types::{Gate, Operation},
};

fn gate(id: Gate, wires: &[u32], params: &[f32]) -> Operation {
    Operation::new(id, wires.to_vec(), params.to_vec())
}

#[test]
fn global_threshold_after_relabeling_matches_dense_at_every_cut() {
    let mut circuit = Circuit::new(6);
    circuit.steps = vec![
        vec![
            gate(Gate::Ry, &[0], &[0.001]),
            gate(Gate::Ry, &[1], &[0.001]),
            gate(Gate::Ry, &[2], &[0.71]),
        ],
        vec![
            gate(Gate::CX, &[0, 3], &[]),
            gate(Gate::CX, &[1, 4], &[]),
            gate(Gate::CX, &[2, 5], &[]),
        ],
        vec![gate(Gate::SqrtZ, &[3], &[]), gate(Gate::Rx, &[2], &[-0.23])],
        vec![gate(Gate::SWAP, &[1, 5], &[])],
    ];
    for step in 0..=4 {
        let state = circuit.run_grouped_prefix(step).unwrap();
        let shots = state.sample(64, 311);
        let dense = circuit
            .run_prefix(step, &Default::default())
            .final_state_vector
            .unwrap();
        for order in [PairedColumns, WireOrder] {
            for cut in 1..order.site_count(6).unwrap() {
                let expected = cut_readout(&dense, 6, order, cut).unwrap();
                let actual = state.cut_readout(order, cut).unwrap();
                assert_eq!(
                    actual.rank,
                    Some(expected.rank as u64),
                    "{step} {order:?} {cut}"
                );
                assert!((actual.entropy_bits - expected.entropy_bits).abs() < 1e-7);
                if step == 2 && order == WireOrder && cut == 3 {
                    assert_eq!(actual.rank, Some(6)); // The two jointly weak modes are below threshold.
                }
            }
        }
        assert_eq!(state.sample(64, 311), shots);
    }
}

fn bell_pairs(pairs: usize) -> Circuit {
    let mut c = Circuit::new(2 * pairs);
    c.steps.push(
        (0..pairs as u32)
            .map(|q| gate(Gate::H, &[q], &[]))
            .collect(),
    );
    c.steps.push(
        (0..pairs as u32)
            .map(|q| gate(Gate::CX, &[q, q + pairs as u32], &[]))
            .collect(),
    );
    c
}

#[test]
fn bell_pair_entropy_survives_the_global_rank_threshold() {
    for (pairs, rank) in [(39, 1u64 << 39), (40, 0), (512, 0)] {
        let state = bell_pairs(pairs).run_grouped_prefix(2).unwrap();
        assert_eq!(state.stored_amplitudes(), 4 * pairs);
        let split = state.cut_readout(WireOrder, pairs).unwrap();
        assert_eq!(split.rank, Some(rank));
        assert_eq!(
            split.certified_rank,
            Some(quantsim_core::BasisIndex::from(1u8) << pairs)
        );
        assert!((split.entropy_bits - pairs as f64).abs() < 1e-10);
        let together = state.cut_readout(PairedColumns, pairs / 2).unwrap();
        assert_eq!(together.rank, Some(1));
        assert_eq!(together.entropy_bits, 0.);
    }
}

#[test]
fn sycamore_patch_matches_dense_and_reference_spectra() {
    let circuit = circuits::load_template("sycamore_patch_16").unwrap();
    for (step, rank, entropy) in [(6, 16, 3.809747195), (32, 256, 7.248559327)] {
        let CompactState::Grouped(state) = circuit.run_compact_prefix(step).unwrap() else {
            panic!("expected grouped patch");
        };
        let dense = circuit
            .run_prefix(step, &Default::default())
            .final_state_vector
            .unwrap();
        for (order, cut) in [(PairedColumns, 4), (WireOrder, 1), (WireOrder, 7)] {
            let expected = cut_readout(&dense, 16, order, cut).unwrap();
            let actual = state.cut_readout(order, cut).unwrap();
            assert_eq!(actual.rank, Some(expected.rank as u64));
            assert!((actual.entropy_bits - expected.entropy_bits).abs() < 1e-6);
            if order == PairedColumns {
                assert_eq!(actual.rank, Some(rank));
                assert!((actual.entropy_bits - entropy).abs() < 1e-6);
            }
        }
    }
}

#[test]
fn many_to_one_reversible_encoding_certifies_rank_in_either_orientation() {
    for (a, b, target, copy) in [(0, 1, 2, 3), (2, 3, 0, 1)] {
        let mut c = Circuit::new(4);
        c.steps = vec![
            vec![gate(Gate::H, &[a], &[]), gate(Gate::H, &[b], &[])],
            vec![gate(Gate::CCNOT, &[a, b, target], &[])],
            vec![gate(Gate::CX, &[target, copy], &[])],
        ];
        let state = c.run_grouped_prefix(3).unwrap();
        let shots = state.sample(64, 311);
        let measured = state.cut_readout(WireOrder, 2).unwrap();
        assert_eq!(measured.certified_rank, Some(2u8.into()));
        assert_eq!(measured.rank, Some(2));
        // Three inputs have AND=0 and one has AND=1.
        assert!((measured.entropy_bits - 0.8112781244591328).abs() < 1e-12);
        assert_eq!(shots, state.sample(64, 311));
    }
}

#[test]
fn balanced_eighteen_wire_factor_uses_only_the_sparse_scan_budget() {
    let mut c = Circuit::new(18);
    c.steps.push(vec![gate(Gate::H, &[0], &[])]);
    for w in 1..18 {
        c.steps.push(vec![gate(Gate::CX, &[0, w], &[])]);
    }
    let state = c.run_grouped_prefix(18).unwrap();
    assert_eq!(state.stored_amplitudes(), 1 << 18);
    let readout = state.cut_readout(WireOrder, 9).unwrap();
    assert_eq!(readout.certified_rank, Some(2u8.into()));
    assert!((readout.entropy_bits - 1.).abs() < 1e-12);
    // Mixing one wire on either side creates a 2-by-2 support block.
    c.steps
        .push(vec![gate(Gate::H, &[0], &[]), gate(Gate::H, &[9], &[])]);
    assert!(c
        .run_grouped_prefix(19)
        .unwrap()
        .cut_readout(WireOrder, 9)
        .is_err());
}
