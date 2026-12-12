//! Exact one-wire Pauli expectations that survive an unavailable controlled unitary.
use super::{Circuit, Gate, Operation, QubitPrep};

#[derive(Default, Clone, Copy)]
struct Expectations {
    x: Option<i8>,
    z: Option<i8>,
}

pub(super) struct Conserved {
    wires: Vec<Expectations>,
}

impl Conserved {
    pub(super) fn prefix(c: &Circuit, steps: usize, budget: u64) -> Self {
        let mut state = Self { wires: Vec::new() };
        if c.initial_state.is_some()
            || (c.num_qubits as u64).saturating_mul(size_of::<Expectations>() as u64) > budget
        {
            return state;
        }
        state.wires = (0..c.num_qubits)
            .map(|q| {
                let (x, z) = match c
                    .initial_preps
                    .get(q)
                    .copied()
                    .flatten()
                    .unwrap_or(QubitPrep::Zero)
                {
                    QubitPrep::Zero => (0, 1),
                    QubitPrep::One => (0, -1),
                    QubitPrep::Plus => (1, 0),
                    QubitPrep::Minus => (-1, 0),
                };
                Expectations {
                    x: Some(x),
                    z: Some(z),
                }
            })
            .collect();
        for op in c.steps.iter().take(steps).flatten() {
            state.apply(op);
        }
        state
    }

    pub(super) fn bytes(&self) -> u64 {
        std::mem::size_of_val(self.wires.as_slice()) as u64
    }

    pub(super) fn probability(&self, q: usize) -> Option<f64> {
        self.wires.get(q)?.z.map(|z| (1. - f64::from(z)) / 2.)
    }

    pub(super) fn any_known(&self) -> bool {
        self.wires
            .iter()
            .any(|expectations| expectations.z.is_some())
    }

    pub(super) fn apply(&mut self, op: &Operation) {
        if self.wires.is_empty() {
            return;
        }
        let first = op.qubits[0] as usize;
        if op.evolution.is_some() {
            // diag(I, U) commutes with Z on the control, even for entangled inputs.
            self.wires[first].x = None;
            for &q in &op.qubits[1..] {
                self.wires[q as usize] = Expectations::default();
            }
            return;
        }
        if op.matrix.is_none() {
            match op.id {
                Gate::SWAP => {
                    self.wires.swap(first, op.qubits[1] as usize);
                    return;
                }
                Gate::H => {
                    let p = &mut self.wires[first];
                    std::mem::swap(&mut p.x, &mut p.z);
                    return;
                }
                Gate::X => {
                    self.wires[first].z = self.wires[first].z.map(|z| -z);
                    return;
                }
                Gate::Z | Gate::ZPow | Gate::Rz | Gate::CZPow | Gate::CZ => {
                    for &q in &op.qubits {
                        self.wires[q as usize].x = None;
                    }
                    return;
                }
                _ => {}
            }
        }
        for &q in &op.qubits {
            self.wires[q as usize] = Expectations::default();
        }
    }
}
