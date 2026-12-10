//! Exercise the realized state at the boundary between phase readout and grouped evolution.
use quantsim_core::{
    circuit::Circuit,
    core::compact::CompactState,
    types::{Gate, Operation},
};
use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};

fn apply(circuit: &mut Circuit, gate: Gate, wires: &[u32], params: &[f32]) {
    circuit
        .steps
        .push(vec![Operation::new(gate, wires.to_vec(), params.to_vec())]);
}

#[test]
fn interacting_bell_pairs_route_by_their_trailing_gates() {
    let mut rng = StdRng::seed_from_u64(69);
    let mut left: Vec<_> = (0..8).collect();
    let mut right: Vec<_> = (8..16).collect();
    left.shuffle(&mut rng);
    right.shuffle(&mut rng);
    let mut circuit = Circuit::new(16);
    for &a in &left {
        apply(&mut circuit, Gate::H, &[a], &[]);
    }
    for (&a, &b) in left.iter().zip(&right) {
        apply(&mut circuit, Gate::CX, &[a, b], &[]);
    }
    for pair in left.windows(2) {
        apply(&mut circuit, Gate::CX, pair, &[]);
    }
    for &b in &right {
        apply(&mut circuit, Gate::H, &[b], &[]);
    }
    for &a in left.iter().step_by(2) {
        apply(&mut circuit, Gate::ZPow, &[a], &[0.25]);
    }
    let state = |c: &Circuit| c.run_compact_prefix(c.steps.len()).unwrap();
    assert!(matches!(state(&circuit), CompactState::CliffordDiagonal(_)));

    let mut interference = circuit.clone();
    apply(&mut interference, Gate::H, &[left[0]], &[]);
    assert!(matches!(
        state(&interference),
        CompactState::CliffordDiagonal(_)
    ));

    for _ in 0..5 {
        let mut order: Vec<_> = (0..16).collect();
        order.shuffle(&mut rng);
        for &wire in &order {
            for gate in [Gate::Ry, Gate::Rz] {
                apply(&mut circuit, gate, &[wire], &[rng.gen_range(-2.5..2.5)]);
            }
        }
        for pair in order.chunks_exact(2) {
            apply(&mut circuit, Gate::CX, pair, &[]);
        }
    }
    assert!(matches!(state(&circuit), CompactState::Grouped(_)));
}
