//! Native in-place updates for rotations and controlled X on a large dense factor.
use super::{Factor, FactorState, Gate, Operation};
use crate::core::engine::QuantumState;
use nalgebra::DMatrix;
use num_complex::{Complex32, Complex64};

impl Factor {
    pub(super) fn apply_dense_pairs(
        &mut self,
        op: &Operation,
        matrix: &DMatrix<Complex32>,
    ) -> bool {
        let (target, control) = match (&op.id, op.qubits.as_slice()) {
            (Gate::Rx | Gate::Ry, [target]) => (self.local_bit(*target), None),
            (Gate::CX, [control, target]) => {
                (self.local_bit(*target), Some(self.local_bit(*control)))
            }
            _ => return false,
        };
        let FactorState::Group(values) = &mut self.state else {
            return false;
        };
        let stride = 1 << target;
        if let Some(control) = control {
            let mask = 1 << control;
            QuantumState::visit_pairs(values, stride, |base, lo, hi| {
                if lo.len() <= mask {
                    if base & mask != 0 {
                        lo.swap_with_slice(hi);
                    }
                } else {
                    for (a, b) in lo
                        .chunks_exact_mut(2 * mask)
                        .zip(hi.chunks_exact_mut(2 * mask))
                    {
                        a[mask..].swap_with_slice(&mut b[mask..]);
                    }
                }
            });
        } else {
            // Both matrices have the same real diagonal. Take coefficients from
            // the registry to retain the grouped engine's rotation convention.
            let c = f64::from(matrix[(0, 0)].re);
            if op.id == Gate::Rx {
                let s = f64::from(matrix[(0, 1)].im);
                QuantumState::visit_pairs(values, stride, |_, lo, hi| {
                    for (a, b) in lo.iter_mut().zip(hi) {
                        (*a, *b) = (
                            Complex64::new(c * a.re - s * b.im, c * a.im + s * b.re),
                            Complex64::new(c * b.re - s * a.im, c * b.im + s * a.re),
                        );
                    }
                });
            } else {
                let s = f64::from(matrix[(1, 0)].re);
                QuantumState::visit_pairs(values, stride, |_, lo, hi| {
                    for (a, b) in lo.iter_mut().zip(hi) {
                        (*a, *b) = (*a * c - *b * s, *a * s + *b * c);
                    }
                });
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::gates::registry::GateRegistry;
    use crate::types::GateMatrix;

    #[test]
    fn undoing_fanout_releases_all_wires_from_a_large_factor() {
        use crate::circuit::Circuit;
        let n = super::super::DENSE_FACTOR_WIRES;
        let mut circuit = Circuit::new(n);
        circuit
            .steps
            .push(vec![Operation::new(Gate::Ry, vec![0], vec![0.7])]);
        let initial = circuit.run_grouped_prefix(1).unwrap();
        for wire in (1..n).chain((1..n).rev()) {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![0, wire as u32], vec![])]);
        }
        let joined = circuit.run_grouped_prefix(n).unwrap();
        assert_eq!(joined.largest_group_size(), n);
        let restored = circuit.run_grouped_prefix(circuit.steps.len()).unwrap();
        assert_eq!(restored.largest_group_size(), 1);
        for basis in [0, 1] {
            assert!(
                (restored.amplitude(basis).unwrap() - initial.amplitude(basis).unwrap()).norm()
                    < 1e-14
            );
        }
        assert!(restored.sample(1024, 42).iter().all(|&shot| shot <= 1));
    }

    #[test]
    fn large_factor_pairs_match_matrix_execution_in_permuted_wire_order() {
        let n = super::super::DENSE_FACTOR_WIRES;
        let mut factor = Factor {
            order: 0,
            wires: (0..n as u32).rev().collect(),
            state: FactorState::Group(
                (0..1 << n)
                    .map(|i: usize| {
                        Complex64::new((i % 83) as f64 / 12345.0, (i % 47) as f64 / 67890.0)
                    })
                    .collect(),
            ),
        };
        let mut reference = factor.clone();
        let registry = GateRegistry::new_with_standard_gates();
        for op in [
            Operation::new(Gate::Rx, vec![0], vec![-1.1]),
            Operation::new(Gate::Ry, vec![15], vec![0.25]),
            Operation::new(Gate::CX, vec![15, 0], vec![]),
            Operation::new(Gate::CX, vec![0, 15], vec![]),
            Operation::new(Gate::CX, vec![1, 0], vec![]),
            Operation::new(Gate::CX, vec![10, 6], vec![]),
        ] {
            let Some(GateMatrix::BigEndian(matrix)) = registry.eval(&op.id, &op.params, &op.qubits)
            else {
                panic!()
            };
            reference.apply_matrix_entries(&op, &matrix);
            reference.normalize_group(&op).unwrap();
            factor.apply_matrix(&op, &registry).unwrap();
            assert!(
                factor.amplitudes().iter().eq(reference.amplitudes()),
                "{}",
                op.id
            );
        }
    }
}
