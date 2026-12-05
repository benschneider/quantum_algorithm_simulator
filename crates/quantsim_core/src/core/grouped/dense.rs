//! Native in-place updates for common gates on a large dense factor.
use super::ordered_norm;
use super::{Factor, FactorState, Gate, Operation};
use nalgebra::DMatrix;
use num_complex::{Complex32, Complex64};

// Take the previous gate's rounded division at the load for this gate.
fn rotate_pairs(
    lo: &mut [Complex64],
    hi: &mut [Complex64],
    norm: f64,
    rotate: impl Fn(Complex64, Complex64) -> (Complex64, Complex64),
) {
    if norm == 1.0 {
        for (a, b) in lo.iter_mut().zip(hi) {
            (*a, *b) = rotate(*a, *b);
        }
    } else {
        for (a, b) in lo.iter_mut().zip(hi) {
            (*a, *b) = rotate(*a / norm, *b / norm);
        }
    }
}

fn controlled_run(lo: &mut [Complex64], hi: &mut [Complex64], active: bool, norm: f64) {
    if norm == 1.0 {
        if active {
            lo.swap_with_slice(hi);
        }
    } else if active {
        rotate_pairs(lo, hi, norm, |a, b| (b, a));
    } else {
        rotate_pairs(lo, hi, norm, |a, b| (a, b));
    }
}

impl Factor {
    pub(super) fn apply_dense_pairs(
        &mut self,
        op: &Operation,
        matrix: &DMatrix<Complex32>,
        input_norm: f64,
        tiles: &mut ordered_norm::GateTiles,
    ) -> Option<f64> {
        let (target, control) = super::dense_pair_operands(op)?;
        let target = self.local_bit(target);
        let control = control.map(|wire| self.local_bit(wire));
        let FactorState::Group(values) = &mut self.state else {
            return None;
        };
        let stride = 1 << target;
        let squared_norm = if let Some(control) = control {
            let mask = 1 << control;
            ordered_norm::update_pairs_and_sum(values, stride, tiles, |base, lo, hi| {
                if lo.len() <= mask {
                    controlled_run(lo, hi, base & mask != 0, input_norm);
                } else {
                    for (a, b) in lo
                        .chunks_exact_mut(2 * mask)
                        .zip(hi.chunks_exact_mut(2 * mask))
                    {
                        let (off_a, on_a) = a.split_at_mut(mask);
                        let (off_b, on_b) = b.split_at_mut(mask);
                        controlled_run(off_a, off_b, false, input_norm);
                        controlled_run(on_a, on_b, true, input_norm);
                    }
                }
            })
        } else {
            // Preserve the rounded coefficients supplied by the gate registry.
            let c = f64::from(matrix[(0, 0)].re);
            if op.id == Gate::H {
                ordered_norm::update_pairs_and_sum(values, stride, tiles, |_, lo, hi| {
                    rotate_pairs(lo, hi, input_norm, |a, b| {
                        // Round the products before adding, including the signed zero
                        // from the registry matrix's dot-product accumulator.
                        let left = Complex64::ZERO + a * c;
                        let right = b * c;
                        (left + right, left - right)
                    });
                })
            } else if op.id == Gate::Rz {
                let low = Complex64::new(c, f64::from(matrix[(0, 0)].im));
                let high =
                    Complex64::new(f64::from(matrix[(1, 1)].re), f64::from(matrix[(1, 1)].im));
                ordered_norm::update_pairs_and_sum(values, stride, tiles, |_, lo, hi| {
                    rotate_pairs(lo, hi, input_norm, |a, b| {
                        // The matrix accumulator starts at +0; retain its signed zeros.
                        (Complex64::ZERO + low * a, Complex64::ZERO + high * b)
                    });
                })
            } else if op.id == Gate::Rx {
                let s = f64::from(matrix[(0, 1)].im);
                ordered_norm::update_pairs_and_sum(values, stride, tiles, |_, lo, hi| {
                    rotate_pairs(lo, hi, input_norm, |a, b| {
                        (
                            Complex64::new(c * a.re - s * b.im, c * a.im + s * b.re),
                            Complex64::new(c * b.re - s * a.im, c * b.im + s * a.re),
                        )
                    });
                })
            } else {
                let s = f64::from(matrix[(1, 0)].re);
                ordered_norm::update_pairs_and_sum(values, stride, tiles, |_, lo, hi| {
                    rotate_pairs(lo, hi, input_norm, |a, b| (a * c - b * s, a * s + b * c));
                })
            }
        };
        Some(squared_norm)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::gates::registry::GateRegistry;
    use crate::types::GateMatrix;

    #[test]
    fn parallel_cx_norm_matches_address_order_for_low_and_high_strides() {
        let width = 18u32;
        let mut input: Vec<_> = (0..1usize << width)
            .map(|i| Complex64::new((i % 199) as f64 / 16381.0, (i % 41) as f64 / 65521.0))
            .collect();
        input[3] = Complex64::new(-0.0, f64::from_bits(1));
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let registry = GateRegistry::new_with_standard_gates();
        for (target, control, divisor) in [
            (1, 16, 1.0),
            (12, 2, 1.017),
            (13, 5, 1.017),
            (17, 14, 1.017),
        ] {
            let mut factor = Factor {
                order: 0,
                wires: (0..width).collect(),
                state: FactorState::Group(input.clone()),
            };
            let op = Operation::new(Gate::CX, vec![control, target], vec![]);
            let Some(GateMatrix::BigEndian(matrix)) = registry.eval(&op.id, &op.params, &op.qubits)
            else {
                panic!()
            };
            let total = pool.install(|| {
                factor
                    .apply_dense_pairs(&op, &matrix, divisor, &mut Default::default())
                    .unwrap()
            });
            let mut expected = 0.0;
            for (i, &z) in factor.amplitudes().iter().enumerate() {
                let source = if i & (1 << control) == 0 {
                    i
                } else {
                    i ^ (1 << target)
                };
                let v = input[source] / divisor;
                assert_eq!(
                    (z.re.to_bits(), z.im.to_bits()),
                    (v.re.to_bits(), v.im.to_bits())
                );
                expected += v.norm_sqr();
            }
            assert_eq!(total.to_bits(), expected.to_bits());
        }
    }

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
    fn single_worker_defers_division_only_until_the_next_compatible_gate() {
        use super::super::EvolutionScratch;
        use crate::circuit::Circuit;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap();
        pool.install(|| {
            let mut circuit = Circuit::new(17);
            circuit
                .steps
                .push(vec![Operation::new(Gate::H, vec![0], vec![])]);
            for q in 1..16 {
                circuit
                    .steps
                    .push(vec![Operation::new(Gate::CX, vec![0, q], vec![])]);
            }
            let mut eager = circuit.run_grouped_prefix(circuit.steps.len()).unwrap();
            let mut deferred = eager.clone();
            let mut scratch = EvolutionScratch::default();
            let mut eager_scratch = EvolutionScratch::default();
            for op in [
                Operation::new(Gate::Ry, vec![0], vec![0.625]),
                Operation::new(Gate::Rz, vec![3], vec![0.375]),
                Operation::new(Gate::X, vec![16], vec![]),
                Operation::new(Gate::Ry, vec![15], vec![-0.625]),
            ] {
                eager
                    .apply(&op, &circuit.registry, &mut eager_scratch)
                    .unwrap();
                eager.take_input_norm(&mut eager_scratch.division, None);
                deferred
                    .apply(&op, &circuit.registry, &mut scratch)
                    .unwrap();
                if op.id == Gate::Ry {
                    assert!(scratch.division.is_some());
                }
                if op.id == Gate::X {
                    assert!(scratch.division.is_none());
                }
            }
            deferred.take_input_norm(&mut scratch.division, None);
            for i in 0..(1 << 17) {
                let z = deferred.amplitude(i).unwrap();
                let expected = eager.amplitude(i).unwrap();
                assert_eq!(
                    (z.re.to_bits(), z.im.to_bits()),
                    (expected.re.to_bits(), expected.im.to_bits())
                );
            }
            assert_eq!(deferred.sample(256, 53), eager.sample(256, 53));
        });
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
        // Exercise signed zeros and the smallest subnormals in both
        // halves of the first rotation pair.
        let FactorState::Group(values) = &mut factor.state else {
            unreachable!()
        };
        for base in [0, 1 << factor.wires.iter().position(|&q| q == 7).unwrap()] {
            values[base] = Complex64::new(-0.0, 0.0);
            values[base + 1] = Complex64::new(-f64::from_bits(1), f64::from_bits(1));
        }
        let mut reference = factor.clone();
        let registry = GateRegistry::new_with_standard_gates();
        for op in [
            Operation::new(Gate::Rz, vec![7], vec![-0.37]),
            Operation::new(Gate::H, vec![7], vec![]),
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
            let update = factor
                .apply_matrix(&op, &registry, 1.0, &mut Default::default())
                .unwrap();
            // A public prefix materializes its last pending division.
            if let super::super::FactorUpdate::DivideLater(norm) = update {
                let FactorState::Group(values) = &mut factor.state else {
                    unreachable!()
                };
                Factor::divide_large_group(values, norm);
            }
            if matches!(op.id, Gate::H | Gate::Rz) {
                for (a, b) in factor.amplitudes().iter().zip(reference.amplitudes()) {
                    assert_eq!(
                        (a.re.to_bits(), a.im.to_bits()),
                        (b.re.to_bits(), b.im.to_bits())
                    );
                }
            }
            assert!(
                factor.amplitudes().iter().eq(reference.amplitudes()),
                "{}",
                op.id
            );
        }
    }
}
