use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};
use std::fs;

pub fn circuit(n: usize, path: &str) -> Circuit {
    let mut circuit = Circuit::new(n);
    for line in fs::read_to_string(path).unwrap().lines() {
        let fields: Vec<_> = line.split_whitespace().collect();
        let q: u32 = fields[1].parse().unwrap();
        let gate = match fields[0] {
            "H" => Gate::H,
            "X" => Gate::X,
            "CX" | "CNOT" => Gate::CX,
            "SWAP" => Gate::SWAP,
            "CZ" => Gate::CZ,
            "T" => Gate::ZPow,
            "Ry" => Gate::Ry,
            "Rz" => Gate::Rz,
            name => panic!("unknown gate {name}"),
        };
        let expected_fields = match gate {
            Gate::CX | Gate::CZ | Gate::SWAP | Gate::Ry | Gate::Rz => 3,
            _ => 2,
        };
        assert_eq!(fields.len(), expected_fields, "invalid gate: {line}");
        let qubits = if matches!(gate, Gate::CX | Gate::CZ | Gate::SWAP) {
            vec![q, fields[2].parse().unwrap()]
        } else {
            vec![q]
        };
        let params = match gate {
            Gate::ZPow => vec![0.25],
            Gate::Ry | Gate::Rz => vec![fields[2].parse().unwrap()],
            _ => vec![],
        };
        circuit
            .steps
            .push(vec![Operation::new(gate, qubits, params)]);
    }
    circuit
}

pub fn indices(n: usize, path: &str) -> Vec<u128> {
    if path == "all" {
        (0..(1u128 << n)).collect()
    } else {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .map(|s| s.parse().unwrap())
            .collect()
    }
}
