//! Fold one-wire gates and preparations into their neighboring two-wire tensors.
//! Internal axes use authored operand order. Output masks use physical wire bits.
use super::{Leaf, MAX_LEAVES};
use crate::{
    circuit::Circuit,
    core::product_state::{z_eigenvalue, Wire},
    types::{Gate, GateMatrix, Operation, Param, QubitPrep},
};
use nalgebra::{Matrix2, Matrix4};
use num_complex::{Complex32, Complex64};
use std::f64::consts::FRAC_1_SQRT_2;

type One = Matrix2<Complex64>;
type Two = Matrix4<Complex64>;

fn widen(z: Complex32) -> Complex64 {
    Complex64::new(z.re.into(), z.im.into())
}

struct Pending {
    edge: Option<usize>,
    // Before the first interaction only the first column is used (the input ket).
    matrix: One,
}

impl Pending {
    fn input(prep: QubitPrep) -> Self {
        let [a, b] = Wire::new(prep).amplitudes;
        Self {
            edge: None,
            matrix: One::new(a, Complex64::ZERO, b, Complex64::ZERO),
        }
    }

    fn identity(edge: usize) -> Self {
        Self {
            edge: Some(edge),
            matrix: One::identity(),
        }
    }

    fn columns(&self) -> usize {
        if self.edge.is_some() {
            2
        } else {
            1
        }
    }
}

// Contract a product input into CX before it becomes an internal bond. A
// Z-eigenstate control selects I or X; an X-eigenstate target kicks I or Z
// back onto the control. The untouched input ket carries its original phase.
fn fold_cx_input(wires: &mut [Pending], a: usize, b: usize) -> bool {
    let control = &wires[a];
    if control.edge.is_none() {
        if control.matrix[(1, 0)] == Complex64::ZERO {
            return true;
        }
        if control.matrix[(0, 0)] == Complex64::ZERO {
            wires[b].matrix.swap_rows(0, 1);
            return true;
        }
    }
    let target = &wires[b];
    if target.edge.is_none() {
        let (zero, one) = (target.matrix[(0, 0)], target.matrix[(1, 0)]);
        if zero == one {
            return true;
        }
        if zero == -one {
            wires[a].matrix.row_mut(1).neg_mut();
            return true;
        }
    }
    false
}

fn one_wire(circuit: &Circuit, op: &Operation) -> Option<One> {
    let z = Complex64::ZERO;
    match (&op.id, op.params.as_slice()) {
        (Gate::H, []) => {
            let h = Complex64::from(FRAC_1_SQRT_2);
            Some(One::new(h, h, h, -h))
        }
        (Gate::Rx | Gate::Ry | Gate::Rz, [Param::Scalar(a)]) if a.is_finite() => {
            let (s, c) = (0.5 * f64::from(*a)).sin_cos();
            let c = Complex64::from(c);
            Some(match op.id {
                Gate::Rx => One::new(c, -Complex64::I * s, -Complex64::I * s, c),
                Gate::Ry => One::new(c, (-s).into(), s.into(), c),
                _ => One::new(c - Complex64::I * s, z, z, c + Complex64::I * s),
            })
        }
        (Gate::ZPow, [Param::Scalar(t)]) if t.is_finite() => {
            Some(One::new(Complex64::ONE, z, z, z_eigenvalue((*t).into())))
        }
        (Gate::XPow | Gate::YPow, [Param::Scalar(a)]) if a.is_finite() => {
            let axis = if op.id == Gate::YPow {
                Complex64::I
            } else {
                Complex64::ONE
            };
            Some(phased_x_power(axis, f64::from(*a)))
        }
        (Gate::PhasedXPow, [Param::Scalar(p), Param::Scalar(a)])
            if p.is_finite() && a.is_finite() =>
        {
            Some(phased_x_power(z_eigenvalue(f64::from(*p)), f64::from(*a)))
        }
        (Gate::X | Gate::Y | Gate::Z | Gate::SqrtX | Gate::SqrtY | Gate::SqrtZ, []) => {
            let values = circuit.registry.single_qubit_coefficients(op)?;
            Some(One::from_row_slice(&values.map(widen)))
        }
        _ => None,
    }
}

// I and the equatorial Pauli have eigenprojectors (I ± P)/2.
// Keeping the identity term preserves the global phase of a power gate.
fn phased_x_power(axis: Complex64, exponent: f64) -> One {
    let e = z_eigenvalue(exponent);
    let diagonal = (Complex64::ONE + e) * 0.5;
    let off = (Complex64::ONE - e) * 0.5;
    One::new(diagonal, off * axis.conj(), off * axis, diagonal)
}

fn two_wire(circuit: &Circuit, op: &Operation) -> Option<Two> {
    match (&op.id, op.params.as_slice()) {
        (Gate::CX | Gate::CY | Gate::CZ | Gate::MOVE | Gate::SYC, [])
        | (Gate::CXPow | Gate::CYPow, [Param::Scalar(_)]) => {
            // The registry's ascending labels give a matrix whose first axis is
            // the first operand. The actual labels are already in our edge list.
            let GateMatrix::BigEndian(m) = circuit.registry.eval(&op.id, &op.params, &[0, 1])?
            else {
                return None;
            };
            Some(Two::from_fn(|r, c| widen(m[(r, c)])))
        }
        (Gate::FSim, [Param::Scalar(theta), Param::Scalar(phi)])
            if theta.is_finite() && phi.is_finite() =>
        {
            let (s, c) = f64::from(*theta).sin_cos();
            let mut m = Two::identity();
            m[(1, 1)] = c.into();
            m[(2, 2)] = c.into();
            m[(1, 2)] = -Complex64::I * s;
            m[(2, 1)] = -Complex64::I * s;
            m[(3, 3)] = Complex64::from_polar(1., -f64::from(*phi));
            Some(m)
        }
        (Gate::CZPow | Gate::CRz, [Param::Scalar(a)]) if a.is_finite() => {
            let mut m = Two::identity();
            m[(3, 3)] = if op.id == Gate::CZPow {
                z_eigenvalue((*a).into())
            } else {
                Complex64::from_polar(1.0, (*a).into())
            };
            Some(m)
        }
        _ => None,
    }
}

mod boundary;
pub(super) use boundary::peel;

pub(super) fn compile(circuit: &Circuit, depth: usize) -> Option<Vec<Leaf>> {
    compile_skipping(circuit, depth, &mut Vec::new())
}

fn compile_skipping(
    circuit: &Circuit,
    depth: usize,
    skip: &mut Vec<(usize, usize)>,
) -> Option<Vec<Leaf>> {
    let width = circuit.num_qubits;
    if !(1..=128).contains(&width) || circuit.initial_state.is_some() {
        return None;
    }
    let mut wires: Vec<_> = (0..width)
        .map(|q| {
            let prep = circuit
                .initial_preps
                .get(q)
                .copied()
                .flatten()
                .unwrap_or(QubitPrep::Zero);
            Pending::input(prep)
        })
        .collect();
    let mut leaves = Vec::new();
    for (step, column) in circuit.steps.get(..depth)?.iter().enumerate() {
        let mut occupied = 0u128;
        for (idx, op) in column.iter().enumerate() {
            if skip.last() == Some(&(step, idx)) {
                skip.pop();
                continue;
            }
            for &q in &op.qubits {
                if q as usize >= width || occupied & (1u128 << q) != 0 {
                    return None;
                }
                occupied |= 1u128 << q;
            }
            if op.matrix.is_some() {
                return None;
            }
            match *op.qubits.as_slice() {
                [q] => {
                    let p = wires.get_mut(q as usize)?;
                    p.matrix = one_wire(circuit, op)? * p.matrix;
                }
                [a, b] => {
                    let (a, b) = (a as usize, b as usize);
                    if op.id == Gate::SWAP && op.params.is_empty() {
                        wires.swap(a, b);
                        continue;
                    }
                    if op.id == Gate::CX && op.params.is_empty() && fold_cx_input(&mut wires, a, b)
                    {
                        continue;
                    }
                    if leaves.len() + width >= MAX_LEAVES {
                        return None;
                    }
                    let (left, right) = (&wires[a], &wires[b]);
                    let matrix = two_wire(circuit, op)? * left.matrix.kronecker(&right.matrix);
                    let first_edge = 2 * leaves.len();
                    let mut axes = vec![first_edge, first_edge + 1];
                    axes.extend(left.edge);
                    axes.extend(right.edge);
                    let mut values = Vec::with_capacity(1 << axes.len());
                    for out in 0..4 {
                        for i in 0..left.columns() {
                            for j in 0..right.columns() {
                                values.push(matrix[(out, 2 * i + j)]);
                            }
                        }
                    }
                    leaves.push(Leaf {
                        axes,
                        mask: 0,
                        values,
                    });
                    wires[a] = Pending::identity(first_edge);
                    wires[b] = Pending::identity(first_edge + 1);
                }
                _ => return None,
            }
        }
    }
    for (q, p) in wires.into_iter().enumerate() {
        let mut values = Vec::with_capacity(2 * p.columns());
        for bit in 0..2 {
            for col in 0..p.columns() {
                values.push(p.matrix[(bit, col)]);
            }
        }
        leaves.push(Leaf {
            axes: p.edge.into_iter().collect(),
            mask: 1 << q,
            values,
        });
    }
    Some(leaves)
}

#[cfg(test)]
mod tests {
    use super::*;

    // Independent sum over every internal edge assignment on this tiny network.
    pub(super) fn amplitude(leaves: &[Leaf], address: u128) -> Complex64 {
        let edges = leaves
            .iter()
            .flat_map(|v| &v.axes)
            .max()
            .map_or(0, |e| e + 1);
        (0..1usize << edges)
            .map(|bits| {
                leaves
                    .iter()
                    .map(|v| {
                        let row = usize::from(v.mask & address != 0);
                        let ix = v
                            .axes
                            .iter()
                            .fold(row, |i, edge| 2 * i + ((bits >> edge) & 1));
                        v.values[ix]
                    })
                    .product::<Complex64>()
            })
            .sum()
    }

    #[test]
    fn pair_tensor_preserves_operand_order_prep_and_phase() {
        let mut c = Circuit::new(3);
        c.initial_preps = vec![
            Some(QubitPrep::Minus),
            Some(QubitPrep::Plus),
            Some(QubitPrep::One),
        ];
        for (gate, qubits, parameters) in [
            (Gate::Rz, vec![0], vec![0.33]),
            (Gate::CX, vec![2, 0], vec![]),
            (Gate::SWAP, vec![0, 1], vec![]),
            (Gate::Ry, vec![1], vec![-0.52]),
            (Gate::CY, vec![0, 1], vec![]),
            (Gate::CZPow, vec![2, 0], vec![-0.25]),
            (Gate::H, vec![1], vec![]),
        ] {
            c.steps.push(vec![Operation::new(gate, qubits, parameters)]);
            let leaves = compile(&c, c.steps.len()).unwrap();
            let dense = c
                .run_readout_prefix(c.steps.len())
                .final_state_vector
                .unwrap();
            for (i, expected) in dense.into_iter().enumerate() {
                assert!((amplitude(&leaves, i as u128) - widen(expected)).norm() < 3e-6);
            }
        }
    }

    #[test]
    fn cx_folds_only_exact_product_eigenstates_and_keeps_phase() {
        let i = Complex64::I;
        for (prep, control) in [
            (QubitPrep::Zero, true),
            (QubitPrep::One, true),
            (QubitPrep::Plus, false),
            (QubitPrep::Minus, false),
        ] {
            let phase = Complex64::from_polar(1.0, 0.31);
            let ket = Pending::input(prep).matrix * phase;
            let map = One::new(i, 1.0.into(), (-2.0).into(), -i);
            let mut wires = [Pending::identity(4), Pending::identity(5)];
            let fixed = usize::from(!control);
            wires[fixed] = Pending {
                edge: None,
                matrix: ket,
            };
            wires[1 - fixed].matrix = map;
            assert!(fold_cx_input(&mut wires, 0, 1));
            assert_eq!(wires[fixed].matrix, ket);
            let mut cx = Two::identity();
            cx.swap_rows(2, 3);
            let input = if control {
                ket.kronecker(&map)
            } else {
                map.kronecker(&ket)
            };
            assert_eq!(wires[0].matrix.kronecker(&wires[1].matrix), cx * input);
        }
        let mut wires = [Pending::identity(4), Pending::input(QubitPrep::Plus)];
        wires[1].matrix[(1, 0)] += Complex64::from(1e-14);
        assert!(!fold_cx_input(&mut wires, 0, 1));
        assert!(!fold_cx_input(
            &mut [Pending::identity(0), Pending::identity(1)],
            0,
            1
        ));
    }

    #[test]
    fn unsupported_operations_decline_the_whole_network() {
        let mut c = Circuit::new(3);
        c.steps = vec![vec![Operation::new(Gate::CCNOT, vec![0, 1, 2], vec![])]];
        assert!(compile(&c, 1).is_none());
        c.steps[0][0] = Operation::new(Gate::Ry, vec![0], vec![f32::NAN]);
        assert!(compile(&c, 1).is_none());
        c.steps[0][0] = Operation::new(Gate::X, vec![0], vec![]);
        c.steps[0][0].matrix = Some(Box::new(GateMatrix::BigEndian(
            nalgebra::DMatrix::identity(2, 2),
        )));
        assert!(compile(&c, 1).is_none());
    }
}
