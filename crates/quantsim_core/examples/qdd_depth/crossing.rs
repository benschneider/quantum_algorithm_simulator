//! Separate the two copies of a Bell register with controlled phases at every crossing.
use quantsim_core::{
    circuit::Circuit,
    types::{Gate, Operation},
};

pub fn circuit(wires: usize, rounds: usize, keep_pairs: bool) -> Circuit {
    assert!((4..=64).contains(&wires) && wires % 2 == 0 && rounds < wires / 2);
    let mut c = Circuit::new(wires);
    let pairs = wires / 2;
    c.steps.push(
        (0..pairs)
            .map(|i| Operation::new(Gate::H, vec![2 * i as u32], vec![]))
            .collect(),
    );
    c.steps.push(
        (0..pairs)
            .map(|i| Operation::new(Gate::CX, vec![2 * i as u32, 2 * i as u32 + 1], vec![]))
            .collect(),
    );
    c.steps.push(
        (1..pairs)
            .map(|i| Operation::new(Gate::CZ, vec![2 * i as u32 - 1, 2 * i as u32], vec![]))
            .collect(),
    );

    let mut order: Vec<_> = (0..wires as u32).collect();
    for _ in 0..rounds {
        let mut phases = Vec::new();
        let mut swaps = Vec::new();
        for i in 0..wires - 1 {
            if order[i] % 2 == 1 && order[i + 1] % 2 == 0 {
                let targets = if keep_pairs {
                    vec![order[i], order[i + 1]]
                } else {
                    vec![i as u32, i as u32 + 1]
                };
                phases.push(Operation::new(Gate::CZPow, targets, vec![0.25]));
                swaps.push(i);
            }
        }
        c.steps.push(phases);
        if !keep_pairs {
            c.steps.push(
                swaps
                    .iter()
                    .map(|&i| Operation::new(Gate::SWAP, vec![i as u32, i as u32 + 1], vec![]))
                    .collect(),
            );
        }
        for i in swaps {
            order.swap(i, i + 1);
        }
    }
    c
}

/// All wires participate, with one independently crossing register per 16-wire block.
pub fn blocks(wires: usize, rounds: usize) -> Circuit {
    assert!(wires > 0 && wires <= 64 && wires % 16 == 0);
    let block = circuit(16, rounds, false);
    let mut c = Circuit::new(wires);
    for step in block.steps {
        let mut layer = Vec::new();
        for offset in (0..wires).step_by(16) {
            for gate in &step {
                let mut copy = gate.clone();
                for wire in &mut copy.qubits {
                    *wire += offset as u32;
                }
                layer.push(copy);
            }
        }
        c.steps.push(layer);
    }
    c
}
