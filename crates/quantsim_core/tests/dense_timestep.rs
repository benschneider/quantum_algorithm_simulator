#![cfg(not(target_arch = "wasm32"))]

use nalgebra::{Complex, DMatrix};
use quantsim_core::{
    circuit::{Circuit, RunOptions},
    engine::QuantumState,
    types::{Gate, GateMatrix, Operation},
};
use rand::{rngs::StdRng, Rng, SeedableRng};
use rayon::ThreadPoolBuilder;

fn fixture(width: usize, seed: u64) -> Circuit {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut circuit = Circuit::new(width);
    // Independent phases make wire permutations visible, even on untouched wires.
    let magnitude = (1.0 / ((1usize << width) as f64).sqrt()) as f32;
    let phases = [
        Complex::new(magnitude, 0.0),
        Complex::new(-magnitude, 0.0),
        Complex::new(0.0, magnitude),
        Complex::new(0.0, -magnitude),
    ];
    circuit.initial_state = Some(
        (0..1usize << width)
            .map(|_| phases[rng.gen_range(0..4)])
            .collect(),
    );
    let mut rotation =
        |gate, wire| Operation::new(gate, vec![wire], vec![rng.gen_range(-2.0..2.0)]);
    let mut overridden = Operation::new(Gate::H, vec![3], vec![]);
    overridden.matrix = Some(Box::new(GateMatrix::BigEndian(DMatrix::from_row_slice(
        2,
        2,
        &[Complex::ZERO, Complex::I, -Complex::ONE, Complex::ZERO],
    ))));
    // Each high-wire or two-wire gate interrupts otherwise slab-local runs.
    circuit.steps.push(vec![
        rotation(Gate::Rx, 0),
        rotation(Gate::Ry, 1),
        rotation(Gate::Ry, width as u32 - 1),
        rotation(Gate::Rz, 2),
        overridden,
        Operation::new(Gate::CZ, vec![4, 12], vec![]),
        Operation::new(Gate::H, vec![5], vec![]),
        rotation(Gate::Rx, 13),
    ]);
    circuit.steps.push(vec![
        Operation::new(Gate::CX, vec![width as u32 - 1, 1], vec![]),
        rotation(Gate::Ry, 3),
        rotation(Gate::Rx, 2),
        rotation(Gate::Rz, 0),
        Operation::new(Gate::CX, vec![4, 14], vec![]),
    ]);
    circuit
}

fn assert_amplitude_bits(actual: &[Complex<f32>], expected: &[Complex<f32>]) {
    assert_eq!(actual.len(), expected.len());
    for (index, (a, e)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(
            (a.re.to_bits(), a.im.to_bits()),
            (e.re.to_bits(), e.im.to_bits()),
            "basis index {index}"
        );
    }
}

#[test]
fn batched_steps_match_one_gate_at_a_time_including_snapshots() {
    let serial = ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    let parallel = ThreadPoolBuilder::new().num_threads(8).build().unwrap();
    for (width, seed) in [(16, 119), (17, 357)] {
        let circuit = fixture(width, seed);
        let expected = serial.install(|| {
            let mut prepared = circuit.clone();
            assert!(prepared.prepare_for_execution().is_empty());
            let mut state =
                QuantumState::from_vector(width, prepared.initial_state.as_deref().unwrap())
                    .unwrap();
            let mut checkpoints = Vec::new();
            for step in &prepared.steps {
                for op in step {
                    state.apply_operation(op, &prepared.registry);
                }
                checkpoints.push(state.state_vector.as_slice().to_vec());
            }
            checkpoints
        });
        for pool in [&serial, &parallel] {
            for snapshot_state_per_step in [false, true] {
                let result = pool.install(|| {
                    circuit.run(&RunOptions {
                        snapshot_state_per_step,
                        ..Default::default()
                    })
                });
                assert!(result.diagnostics.is_empty());
                let final_state = expected.last().unwrap();
                assert_amplitude_bits(result.final_state_vector.as_deref().unwrap(), final_state);
                assert_eq!(result.final_probabilities.len(), final_state.len());
                assert!(result
                    .final_probabilities
                    .iter()
                    .zip(final_state)
                    .all(|(p, a)| p.to_bits() == a.norm_sqr().to_bits()));
                if snapshot_state_per_step {
                    assert_eq!(result.snapshots.len(), expected.len());
                    for (index, (snapshot, checkpoint)) in
                        result.snapshots.iter().zip(&expected).enumerate()
                    {
                        assert_eq!(snapshot.step_index, index);
                        assert_amplitude_bits(snapshot.state.as_deref().unwrap(), checkpoint);
                    }
                } else {
                    assert!(result.snapshots.is_empty());
                }
            }
        }
    }
}
