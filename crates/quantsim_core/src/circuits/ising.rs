//! An open spin chain with a staggered field and one layer of Ising interactions.
use crate::{
    circuit::{Circuit, CircuitData, CircuitSection},
    types::{Gate, Operation},
};
use std::f32::consts::{FRAC_PI_2, FRAC_PI_4};
use std::sync::LazyLock;

pub(super) const NAME: &str = "ising_chain_1000.json";
pub(super) static JSON: LazyLock<String> = LazyLock::new(|| {
    let mut circuit = Circuit::new(1000);
    circuit.steps = vec![Vec::new(); 9];
    for q in 0..circuit.num_qubits as u32 {
        circuit.steps[0].push(Operation::new(Gate::H, vec![q], vec![]));
        if q % 2 == 1 {
            circuit.steps[1].push(Operation::new(Gate::Rz, vec![q], vec![FRAC_PI_2]));
        }
        circuit.steps[8].push(Operation::new(Gate::H, vec![q], vec![]));
    }
    // CX, Rz, CX rotates the phase according to the two spins' Z parity.
    for parity in 0..2 {
        let start = 2 + 3 * parity;
        for q in (parity as u32..circuit.num_qubits as u32 - 1).step_by(2) {
            let cx = Operation::new(Gate::CX, vec![q, q + 1], vec![]);
            circuit.steps[start].push(cx.clone());
            circuit.steps[start + 1].push(Operation::new(Gate::Rz, vec![q + 1], vec![FRAC_PI_4]));
            circuit.steps[start + 2].push(cx);
        }
    }
    for (start, end, label, description) in [
        (1, 1, "Prepare spins", "H gives every spin a 50% chance of reading 1."),
        (2, 2, "Phase on odd wires", "Rz adds a quarter turn of phase to every odd wire. The probabilities still read 50%."),
        (3, 5, "Couple even bonds", "Each CX, Rz, CX sequence couples two spins. Inspect q0 and q1 to see the first pair."),
        (6, 8, "Couple odd bonds", "The same interaction now joins adjacent pairs. Each interior spin has two neighbors."),
        (9, 9, "Read the interference", "H turns phase differences into different probabilities. Compare q0, q1 and q2. Try removing the step 2 rotation from q1 and run again."),
    ] {
        circuit.sections.push(CircuitSection {
            start, end, label: label.into(), description: description.into(), automatic: false,
        });
    }
    serde_json::to_string(&CircuitData::from(circuit)).expect("valid Ising teaching circuit")
});
