use num_complex::Complex64;
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    grouped::GroupedState,
    types::{Gate, Operation, QubitPrep},
    BasisIndex,
};

fn star_edges(circuit: &mut Circuit, hub: u32, leaves: impl IntoIterator<Item = u32>) {
    for (edge, leaf) in leaves.into_iter().enumerate() {
        let operands = if edge % 2 == 0 {
            [hub, leaf]
        } else {
            [leaf, hub]
        };
        let exponent = if edge % 3 == 0 { -0.5 } else { 0.5 };
        circuit.steps.push(vec![Operation::new(
            Gate::CZPow,
            operands.to_vec(),
            vec![exponent],
        )]);
    }
}

fn compact(circuit: &Circuit, depth: usize) -> GroupedState {
    match circuit.run_compact_prefix(depth).unwrap() {
        CompactState::Grouped(state) => state,
        _ => panic!("expected grouped execution for this long-range star"),
    }
}

fn assert_matches_grouped(circuit: &Circuit, compressed: bool) {
    let depth = circuit.steps.len();
    let state = compact(circuit, depth);
    let dense = circuit.run_grouped_prefix(depth).unwrap();
    if compressed {
        assert!(state.stored_amplitudes() < 16 * circuit.num_qubits);
        assert!(dense.stored_amplitudes() >= 1 << 18);
    }
    assert_eq!(state.basis_slice(), dense.basis_slice());
    assert_eq!(state.basis_slice_wide(), dense.basis_slice_wide());
    assert!((state.reference_phase() - dense.reference_phase()).norm() < 1e-12);
    for q in 0..=circuit.num_qubits {
        assert_eq!(state.group_wires(q), dense.group_wires(q));
        assert_eq!(state.probability_one(q), dense.probability_one(q));
    }
    let mask = (1u128 << circuit.num_qubits) - 1;
    for address in [0, mask, mask / 3, mask / 5, mask >> 1, 3]
        .into_iter()
        .chain((0..circuit.num_qubits).map(|q| 1 << q))
    {
        let expected = dense.amplitude(address).unwrap();
        let actual = state.amplitude(address).unwrap();
        assert!((actual - expected).norm() * 2f64.powf(circuit.num_qubits as f64 / 2.0) < 1e-12);
        assert_eq!(state.amplitude_wide(&address.into()), Some(actual));
    }
    assert!(state.amplitude(mask + 1).is_none());
    for seed in [19, 73] {
        let shots = dense.sample(257, seed);
        assert_eq!(state.sample(257, seed), shots);
        let wide: Vec<_> = shots.into_iter().map(BasisIndex::from).collect();
        assert_eq!(state.sample_wide(257, seed), wide);
    }
}

fn shuffled_star(explicit_preps: bool) -> Circuit {
    // Physical labels scramble the dense factor's local bit order and leave
    // three independent wires interspersed with the star's leaves.
    let mut circuit = Circuit::new(22);
    let signs = |q: u32| q % 4 == 2;
    if explicit_preps {
        for (q, slot) in circuit.initial_preps.iter_mut().enumerate() {
            *slot = Some(if signs(q as u32) {
                QubitPrep::Minus
            } else {
                QubitPrep::Plus
            });
        }
    } else {
        circuit.steps.push(
            (0..22)
                .map(|q| Operation::new(Gate::H, vec![q], vec![]))
                .collect(),
        );
        circuit.steps.push(
            (0..22)
                .filter(|&q| signs(q))
                .map(|q| Operation::new(Gate::Z, vec![q], vec![]))
                .collect(),
        );
    }
    let leaves = (0..22)
        .map(|i| (7 * i + 1) % 22)
        .filter(|q| ![2, 6, 11, 20].contains(q));
    star_edges(&mut circuit, 6, leaves);
    circuit
}

#[test]
fn shuffled_signed_stars_preserve_grouped_readout_and_seed_stream() {
    for explicit_preps in [false, true] {
        assert_matches_grouped(&shuffled_star(explicit_preps), true);
    }
}

#[test]
fn later_h_and_repeated_phase_preserve_interference_and_shots() {
    for gate in [Gate::H, Gate::CZPow] {
        let mut circuit = shuffled_star(true);
        let op = match gate {
            Gate::H => Operation::new(gate, vec![6], vec![]),
            // Undo the first negative quarter turn.
            _ => Operation::new(gate, vec![1, 6], vec![0.5]),
        };
        circuit.steps.push(vec![op]);
        assert_matches_grouped(&circuit, false);
    }
}

#[test]
fn nonuniform_leaf_and_nonquarter_phase_keep_their_amplitudes() {
    let mut fixed = shuffled_star(true);
    fixed.initial_preps[1] = Some(QubitPrep::One);
    assert_matches_grouped(&fixed, false);

    let mut other_phase = shuffled_star(true);
    other_phase.steps[0][0] = Operation::new(Gate::CZPow, vec![6, 1], vec![0.375]);
    assert_matches_grouped(&other_phase, false);
}

#[test]
fn wide_star_uses_every_address_and_sample_bit() {
    const HUB: u32 = 130;
    let mut circuit = Circuit::new(131);
    circuit.initial_preps.fill(Some(QubitPrep::Plus));
    circuit.initial_preps[129] = Some(QubitPrep::Minus);
    star_edges(&mut circuit, HUB, 0..HUB);
    // Catch a routing regression before asking for an exponential group.
    assert!(compact(&circuit, 18).stored_amplitudes() < 16 * circuit.num_qubits);
    let state = compact(&circuit, circuit.steps.len());
    assert_eq!(state.largest_group_size(), 131);
    assert!(state.stored_amplitudes() < 16 * circuit.num_qubits);
    let one = BasisIndex::from(1u8);
    assert_eq!(state.basis_slice_wide(), (BasisIndex::ZERO, one.clone()));
    assert_eq!(state.reference_phase(), Complex64::ONE);
    let hub = &one << HUB as usize;
    let last = &one << 129usize;
    let magnitude = 2f64.powf(-65.5);
    for (address, phase) in [
        (BasisIndex::ZERO, Complex64::ONE),
        (last.clone(), -Complex64::ONE),
        (&hub | &last, Complex64::I),
        (&hub | &one, -Complex64::I),
        (&hub | &last | &one, Complex64::ONE),
    ] {
        let actual = state.amplitude_wide(&address).unwrap();
        assert!((actual / magnitude - phase).norm() < 1e-12);
    }
    assert!(state.amplitude_wide(&(&one << 131usize)).is_none());
    assert_eq!(state.sample_wide(0, 41), vec![]);
    let shots = state.sample_wide(256, 41);
    assert_eq!(state.sample_wide(256, 41), shots);
    assert!(shots.iter().all(|s| s.bits() <= 131));
    for q in 0..=HUB {
        assert_eq!(state.probability_one(q as usize), Some(0.5));
        let ones = shots.iter().filter(|s| s.bit(q.into())).count();
        assert!((64..=192).contains(&ones), "wire {q} has {ones} ones");
    }
}
