use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    grouped::GroupedState,
    types::{Gate, Operation, QubitPrep},
};

fn edge(a: u32, b: u32, turn: f32) -> Operation {
    Operation::new(Gate::CZPow, vec![a, b], vec![turn])
}

fn graph() -> Circuit {
    let mut circuit = Circuit::new(18);
    for (wire, prep) in circuit.initial_preps.iter_mut().enumerate() {
        *prep = Some(if wire == 17 {
            QubitPrep::One // spectator with nonuniform support
        } else if wire % 3 == 1 {
            QubitPrep::Minus
        } else {
            QubitPrep::Plus
        });
    }
    // Join multiple existing groups in a few layers, including reversed
    // operands and long edges that exclude linear MPS.
    for stride in [1u32, 2, 4, 8, 16] {
        circuit.steps.push(
            (0..17 - stride)
                .step_by(2 * stride as usize)
                .map(|q| edge(q + stride, q, 0.5))
                .collect(),
        );
    }
    // Close cycles, combine two equal turns, and cancel a chord while all
    // its endpoints still belong to the component.
    for (a, b, turn) in [(1, 9, -0.5), (9, 1, -0.5), (3, 13, -0.5), (13, 3, 0.5)] {
        circuit.steps.push(vec![edge(a, b, turn)]);
    }
    circuit
}

fn auto_and_dense(circuit: &Circuit, depth: usize) -> (GroupedState, GroupedState) {
    let CompactState::Grouped(auto) = circuit.run_compact_prefix(depth).unwrap() else {
        panic!("expected grouped state");
    };
    let dense = circuit.run_grouped_prefix(depth).unwrap();
    for q in 0..circuit.num_qubits {
        assert_eq!(auto.group_wires(q), dense.group_wires(q));
        assert_eq!(auto.probability_one(q), dense.probability_one(q));
    }
    assert_eq!(auto.basis_slice_wide(), dense.basis_slice_wide());
    assert_eq!(auto.reference_phase(), dense.reference_phase());
    for seed in [0, 311, 1273] {
        assert_eq!(auto.sample(257, seed), dense.sample(257, seed));
    }
    (auto, dense)
}

#[test]
fn cycles_and_parallel_component_merges_preserve_dense_order_and_shots() {
    let circuit = graph();
    let (auto, dense) = auto_and_dense(&circuit, circuit.steps.len());
    assert!(auto.stored_amplitudes() < 100);
    assert!(dense.stored_amplitudes() >= 1 << 17);
    for index in 0..1u128 << circuit.num_qubits {
        assert_eq!(
            auto.amplitude(index),
            dense.amplitude(index),
            "basis {index}"
        );
    }
}

#[test]
fn cancellation_that_detaches_then_rejoins_a_leaf_preserves_seeded_stream() {
    let mut circuit = graph();
    circuit.steps.push(vec![edge(16, 0, -0.5)]);
    circuit.steps.push(vec![edge(16, 3, 0.5)]);
    for depth in [circuit.steps.len() - 1, circuit.steps.len()] {
        let (auto, dense) = auto_and_dense(&circuit, depth);
        for index in [0, 1 << 17, 0x23391, 0x3ffff] {
            assert_eq!(auto.amplitude(index), dense.amplitude(index));
        }
    }
}
