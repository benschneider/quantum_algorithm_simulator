//! Bounded product evolution for one connected component in an authored circuit.
use super::{Circuit, Gate, Operation, ProductState, QubitPrep, Wire};
use crate::core::grouped::certifies_product_operations;
use crate::types::Param;

/// Conservative separability certificate. A declined plan can still be separable.
/// The operations must be supplied in execution order, on the listed physical wires.
pub struct ProductComponent<'a> {
    circuit: &'a Circuit,
    wires: &'a [usize],
    ops: &'a [&'a Operation],
}

impl<'a> ProductComponent<'a> {
    pub fn new(circuit: &'a Circuit, wires: &'a [usize], ops: &'a [&'a Operation]) -> Option<Self> {
        if circuit.initial_state.is_some()
            || wires.is_empty()
            || wires.windows(2).any(|w| w[0] >= w[1])
            || wires.last()? >= &circuit.num_qubits
        {
            return None;
        }
        for &op in ops {
            let supported = match op.qubits.as_slice() {
                [_] => op.id != Gate::Custom,
                [a, b] => {
                    a != b
                        && matches!(
                            op.id,
                            Gate::CX | Gate::CZ | Gate::CZPow | Gate::CRz | Gate::SWAP
                        )
                }
                _ => false,
            };
            let meta = circuit.registry.get_meta(&op.id)?;
            if !supported
                || op.matrix.is_some()
                || op.qubits.len() != meta.arity.as_usize()
                || op.params.len() != meta.parameter_labels().len()
                || op.params.iter().any(|Param::Scalar(p)| !p.is_finite())
                || op
                    .qubits
                    .iter()
                    .any(|q| wires.binary_search(&(*q as usize)).is_err())
            {
                return None;
            }
        }
        certifies_product_operations(circuit, ops).then_some(Self {
            circuit,
            wires,
            ops,
        })
    }

    /// Major heap buffers: both complex amplitudes and the eigenstate flag per
    /// wire, plus space for a registry gate's temporary 2x2 complex-f32 matrix.
    /// X and Y powers use fixed-size coefficients on the stack.
    pub fn workspace_bytes(&self) -> u64 {
        std::mem::size_of::<Wire>() as u64 * self.wires.len() as u64
            + std::mem::size_of::<[num_complex::Complex32; 4]>() as u64
    }

    /// Factor index i in the returned state corresponds to wires[i] in the caller.
    pub fn run(&self) -> Result<ProductState, String> {
        let mut state = ProductState {
            wires: self
                .wires
                .iter()
                .map(|&q| {
                    Wire::new(
                        self.circuit
                            .initial_preps
                            .get(q)
                            .copied()
                            .flatten()
                            .unwrap_or(QubitPrep::Zero),
                    )
                })
                .collect(),
        };
        for &op in self.ops {
            let mut local = [0; 2];
            for (index, q) in local.iter_mut().zip(&op.qubits) {
                *index = self
                    .wires
                    .binary_search(&(*q as usize))
                    .expect("validated wire") as u32;
            }
            state.apply_on(op, &local[..op.qubits.len()], &self.circuit.registry)?;
        }
        Ok(state)
    }
}
