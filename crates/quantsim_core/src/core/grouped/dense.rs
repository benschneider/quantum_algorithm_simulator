//! In-place pair updates for common gates on a joined factor.
use super::{Factor, FactorState, Gate, Operation};
use nalgebra::DMatrix;
use num_complex::{Complex32, Complex64};

#[cfg(not(target_arch = "wasm32"))]
pub(super) use super::ordered_norm::GateTiles;
#[cfg(target_arch = "wasm32")]
pub(super) type GateTiles = ();

// POSITIVE_ZEROS requires a leading +0 in each native output component.
// Adding or subtracting a second rounded product preserves that zero sign.
pub(super) fn update_pairs_and_sum<const POSITIVE_ZEROS: bool>(
    values: &mut [Complex64],
    stride: usize,
    min_span: usize,
    _tiles: &mut GateTiles,
    update: impl Fn(usize, &mut [Complex64], &mut [Complex64]) + Sync,
) -> f64 {
    #[cfg(not(target_arch = "wasm32"))]
    if _tiles.use_ordered_pairs(values.len()) {
        let restore = !POSITIVE_ZEROS && values.len() < 1 << super::DENSE_FACTOR_WIRES;
        return super::ordered_norm::update_pairs(
            values, stride, min_span, _tiles, restore, update,
        );
    }
    serial_pairs::<POSITIVE_ZEROS>(values, stride, min_span, update)
}

// Isolating the serial traversal keeps its code generation independent
// of the extra scheduling branch (see the early-pool comparison).
#[cfg_attr(not(target_arch = "wasm32"), inline(never))]
fn serial_pairs<const POSITIVE_ZEROS: bool>(
    values: &mut [Complex64],
    stride: usize,
    min_span: usize,
    update: impl Fn(usize, &mut [Complex64], &mut [Complex64]) + Sync,
) -> f64 {
    crate::core::engine::QuantumState::visit_pair_spans(values, stride, min_span, update);
    super::mass::pair_sum::<POSITIVE_ZEROS>(values)
}

// Take the previous gate's rounded division at the load for this gate.
pub(super) fn rotate_pairs<V: Copy + std::ops::Div<f64, Output = V>>(
    lo: &mut [V],
    hi: &mut [V],
    norm: f64,
    rotate: impl Fn(V, V) -> (V, V),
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

// Short control spans occur inside the innermost pair loop.
#[cfg_attr(not(target_arch = "wasm32"), inline(always))]
fn controlled_run<V: Copy + std::ops::Div<f64, Output = V>>(
    lo: &mut [V],
    hi: &mut [V],
    active: bool,
    norm: f64,
) {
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

use std::ops::{Add, Div, Mul, Sub};
pub(super) trait Pair:
    Copy
    + Default
    + Div<f64, Output = Self>
    + Mul<f64, Output = Self>
    + Add<Output = Self>
    + Sub<Output = Self>
{
}
impl Pair for Complex64 {}
#[cfg(not(target_arch = "wasm32"))]
impl Pair for f64 {}
pub(super) fn cx<V: Pair>(
    mask: usize,
    input_norm: f64,
) -> impl Fn(usize, &mut [V], &mut [V]) + Sync {
    move |base, lo, hi| {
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
    }
}
pub(super) fn hadamard<V: Pair>(
    c: f64,
    input_norm: f64,
) -> impl Fn(usize, &mut [V], &mut [V]) + Sync {
    move |_, lo, hi| {
        rotate_pairs(lo, hi, input_norm, |a, b| {
            // Round the products before adding, including the signed zero
            // from the registry matrix's dot-product accumulator.
            let left = V::default() + a * c;
            let right = b * c;
            (left + right, left - right)
        });
    }
}
pub(super) fn ry<V: Pair>(
    c: f64,
    s: f64,
    input_norm: f64,
) -> impl Fn(usize, &mut [V], &mut [V]) + Sync {
    move |_, lo, hi| {
        rotate_pairs(lo, hi, input_norm, |a, b| (a * c - b * s, a * s + b * c));
    }
}
impl Factor {
    pub(super) fn apply_dense_pairs(
        &mut self,
        op: &Operation,
        matrix: &DMatrix<Complex32>,
        input_norm: f64,
        tiles: &mut GateTiles,
    ) -> Option<f64> {
        let (target, control) = super::dense_pair_operands(op)?;
        let target = self.local_bit(target);
        let control = control.map(|wire| self.local_bit(wire));
        let FactorState::Group(values) = &mut self.state else {
            return None;
        };
        let stride = 1 << target;
        let squared_norm = if let Some(control) = control {
            update_pairs_and_sum::<false>(values, stride, 1, tiles, cx(1 << control, input_norm))
        } else {
            let c = f64::from(matrix[(0, 0)].re);
            if op.id == Gate::H {
                update_pairs_and_sum::<true>(values, stride, 1, tiles, hadamard(c, input_norm))
            } else if op.id == Gate::Rz {
                let low = Complex64::new(c, f64::from(matrix[(0, 0)].im));
                let high =
                    Complex64::new(f64::from(matrix[(1, 1)].re), f64::from(matrix[(1, 1)].im));
                update_pairs_and_sum::<true>(values, stride, 1, tiles, |_, lo, hi| {
                    rotate_pairs(lo, hi, input_norm, |a, b| {
                        // The matrix accumulator starts at +0; retain its signed zeros.
                        (Complex64::ZERO + low * a, Complex64::ZERO + high * b)
                    });
                })
            } else if op.id == Gate::Rx {
                let s = f64::from(matrix[(0, 1)].im);
                update_pairs_and_sum::<false>(values, stride, 1, tiles, |_, lo, hi| {
                    rotate_pairs(lo, hi, input_norm, |a, b| {
                        (
                            Complex64::new(c * a.re - s * b.im, c * a.im + s * b.re),
                            Complex64::new(c * b.re - s * a.im, c * b.im + s * a.re),
                        )
                    });
                })
            } else {
                let s = f64::from(matrix[(1, 0)].re);
                update_pairs_and_sum::<false>(values, stride, 1, tiles, ry(c, s, input_norm))
            }
        };
        Some(squared_norm)
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::core::gates::registry::GateRegistry;
    use crate::types::GateMatrix;

    #[test]
    fn matrix_origin_zero_signs_survive_small_pair_norms() {
        let registry = GateRegistry::new_with_standard_gates();
        let tiny = f64::from_bits(1);
        let input = [-0.0, 0.0, tiny, -tiny, 0.125, -0.125, 0.375, -0.375];
        for width in [6, 10, 15] {
            for gate in [Gate::H, Gate::Rz, Gate::Rx, Gate::Ry, Gate::CX] {
                let mut op = Operation::new(gate, vec![0], vec![]);
                if op.id == Gate::CX {
                    op.qubits.push(width - 1);
                }
                if matches!(op.id, Gate::Rx | Gate::Ry | Gate::Rz) {
                    op.params.push(crate::types::Param::Scalar(-4.25));
                }
                let Some(GateMatrix::BigEndian(matrix)) =
                    registry.eval(&op.id, &op.params, &op.qubits)
                else {
                    panic!()
                };
                for divisor in [1., 2.5] {
                    let values: Vec<_> = (0..1usize << width)
                        .map(|i| Complex64::new(input[i % 8], input[(i / 8 + i) % 8]))
                        .collect();
                    let mut tested = Factor {
                        order: 0,
                        wires: (0..width).collect(),
                        state: FactorState::Group(values),
                    };
                    let mut expected = tested.clone();
                    if let FactorState::Group(v) = &mut expected.state {
                        for x in v {
                            *x /= divisor;
                        }
                    }
                    expected.apply_matrix_entries(&op, &matrix);
                    let sum = tested
                        .apply_dense_pairs(&op, &matrix, divisor, &mut Default::default())
                        .unwrap();
                    let mut want = 0.;
                    for (x, y) in tested.amplitudes().iter().zip(expected.amplitudes()) {
                        assert_eq!(
                            (x.re.to_bits(), x.im.to_bits()),
                            (y.re.to_bits(), y.im.to_bits())
                        );
                        want += y.norm_sqr();
                    }
                    assert_eq!(sum.to_bits(), want.to_bits());
                }
            }
        }
    }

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
    fn pairs_match_matrix_execution_in_permuted_wire_order() {
        for n in [12, super::super::DENSE_FACTOR_WIRES] {
            check_pairs(n);
        }
    }

    fn check_pairs(n: usize) {
        let last = n as u32 - 1;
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
            Operation::new(Gate::Ry, vec![last], vec![0.25]),
            Operation::new(Gate::CX, vec![last, 0], vec![]),
            Operation::new(Gate::CX, vec![0, last], vec![]),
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
                .apply_evaluated_matrix(&op, &matrix, 1.0, &mut Default::default())
                .unwrap();
            // A public prefix materializes its last pending division.
            if let super::super::FactorUpdate::DivideLater(norm) = update {
                let FactorState::Group(values) = &mut factor.state else {
                    unreachable!()
                };
                Factor::divide_group(values, norm);
            }
            if n < super::super::DENSE_FACTOR_WIRES || matches!(op.id, Gate::H | Gate::Rz) {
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
