//! Matched control for the cost of explicit matrices on authored operations.
#[path = "../../../gate-dominance/src/heap.rs"]
mod heap;

use quantsim_core::{
    circuit::Circuit,
    types::{Gate, GateMatrix, Operation},
};
use std::{env, time::Instant};

fn memory_budget() -> usize {
    5_000_000_000
}

fn main() {
    let mode = env::args().nth(1).unwrap();
    let mut circuit = Circuit::new(1);
    let mut op = Operation::new(Gate::X, vec![0], vec![]);
    if mode != "builtin" {
        let x = circuit.registry.eval(&Gate::X, &[], &[0]).unwrap();
        let matrix = match mode.as_str() {
            "dense" => GateMatrix::BigEndian(x.to_dmatrix()),
            "sparse" => GateMatrix::LittleEndian(x.to_sparse_matrix()),
            _ => panic!("unknown mode"),
        };
        op.id = Gate::Custom;
        // Works with both the owned and boxed Operation matrix field.
        op.matrix = Some(matrix.into());
    }

    let baseline = heap::start();
    let start = Instant::now();
    circuit.steps = (0..20_001).map(|_| vec![op.clone()]).collect();
    let authored = start.elapsed();
    let retained = heap::start() - baseline;
    let result = circuit.run(&Default::default());
    let elapsed = start.elapsed();
    assert!(result.diagnostics.is_empty());
    let state = result.final_state_vector.unwrap();
    assert_eq!(state.len(), 2);
    assert_eq!(state[0], num_complex::Complex32::ZERO);
    assert_eq!(state[1], num_complex::Complex32::ONE);
    println!(
        "{retained},{},{},{}",
        heap::peak() - baseline,
        authored.as_nanos(),
        elapsed.as_nanos()
    );
}
