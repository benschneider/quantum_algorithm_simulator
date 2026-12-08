//! PNNL DM-Sim / QASMBench's published ising_model_n1000.qasm.
//! Each TSV row preserves the angles on one source wire: its two final Rz
//! rotations, then the control and target angles for its bond to the next wire.
//! The last wire has no outgoing bond. Keep even signed zeros as authored.
//! Original QASM SHA-256: 1266060c891453108cf8ac3cff768f519137735c7a40ccb7b43e8c8deb239d59.
use quantsim_core::{
    circuit::{Circuit, CircuitSection},
    types::{Gate, Operation},
};

const ANGLES: &str = include_str!("../../../assets/benchmarks/ising_1000/angles.tsv");

pub(super) fn circuit() -> Circuit {
    let mut circuit = Circuit::new(1000);
    circuit.steps = vec![vec![]; 15];
    let h = |q| Operation::new(Gate::H, vec![q], vec![]);
    let rz = |q, angle| Operation::new(Gate::Rz, vec![q], vec![angle]);
    let cx = |a, b| Operation::new(Gate::CX, vec![a, b], vec![]);
    for (wire, row) in ANGLES.lines().enumerate() {
        let q = wire as u32;
        let mut angles = row
            .split_whitespace()
            .map(|s| s.parse::<f32>().expect("published angle"));
        let final_a = angles.next().expect("first final rotation");
        let final_b = angles.next().expect("second final rotation");
        circuit.steps[0].push(h(q));
        if let Some(a) = angles.next() {
            let b = angles.next().expect("bond target angle");
            // The source lists one bond at a time. Disjoint even bonds can
            // run in parallel, then disjoint odd bonds, preserving wire order.
            let start = 1 + 5 * (wire % 2);
            circuit.steps[start].push(rz(q, a));
            circuit.steps[start].push(rz(q + 1, b));
            circuit.steps[start + 1].push(rz(q + 1, b));
            circuit.steps[start + 2].push(cx(q, q + 1));
            circuit.steps[start + 3].push(rz(q + 1, a));
            circuit.steps[start + 4].push(cx(q, q + 1));
        }
        circuit.steps[11].push(h(q));
        circuit.steps[12].push(rz(q, final_a));
        circuit.steps[13].push(h(q));
        circuit.steps[14].push(rz(q, final_b));
    }
    circuit.sections = [
        (1, 1, "Prepare the spins", "Apply H on every wire. Each spin has equal probabilities for 0 and 1."),
        (2, 6, "Even bonds", "Apply the published rotations and CNOTs to pairs (0, 1), (2, 3), and so on."),
        (7, 11, "Odd bonds", "Couple the neighboring pairs (1, 2), (3, 4), and so on until the chain is connected."),
        (12, 15, "Final rotations", "Follow the two H and two zero-angle Rz gates on each wire. The source then measures wires 0 through 499 in the Z basis."),
    ].into_iter().map(|(start, end, label, description)| CircuitSection {
        start, end, label: label.into(), description: description.into(), automatic: false,
    }).collect();
    circuit
}

#[cfg(test)]
mod tests {
    use super::*;
    use bitcoin_hashes::{sha256, Hash};
    use quantsim_core::types::Param;

    #[test]
    fn every_wire_has_the_original_sequence_of_gates_operands_and_f32_angles() {
        // Independently computed from the pinned QASM in file order. Append
        // gate name + NUL, ordered u32 operands and any f32 angle (all LE)
        // to every participating wire's trace, then concatenate in wire order.
        let circuit = circuit();
        let mut wires = vec![Vec::new(); circuit.num_qubits];
        let mut counts = [0; 3];
        for column in &circuit.steps {
            let mut occupied = vec![false; circuit.num_qubits];
            for op in column {
                let (name, kind) = match op.id {
                    Gate::H => ("h", 0),
                    Gate::Rz => ("rz", 1),
                    Gate::CX => ("cx", 2),
                    _ => panic!("unexpected gate"),
                };
                counts[kind] += 1;
                for &q in &op.qubits {
                    assert!(!std::mem::replace(&mut occupied[q as usize], true));
                    let stream = &mut wires[q as usize];
                    stream.extend(name.bytes());
                    stream.push(0);
                    for &operand in &op.qubits {
                        stream.extend(operand.to_le_bytes());
                    }
                    for Param::Scalar(angle) in &op.params {
                        stream.extend(angle.to_le_bytes());
                    }
                }
            }
        }
        assert_eq!(counts, [3000, 5996, 1998]);
        assert_eq!(
            sha256::Hash::hash(&wires.concat()).to_string(),
            "b19e738c0f127bfa3201c867a4bb45aa4f86307e7b85dbb182145ca84325ad91"
        );
    }
}

#[cfg(test)]
#[path = "reference_tests.rs"]
mod reference_tests;
