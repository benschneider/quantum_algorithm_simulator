//! Fold one-wire gates and preparations into their neighboring two-wire tensors.
//! Internal axes use authored operand order. Output masks use physical wire bits.
use super::{Leaf, MAX_LEAVES};
use crate::{
    circuit::Circuit,
    core::gates::{pauli_power_matrix, phased_x_power},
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

    fn output_leaf(&self, mask: u128) -> Leaf {
        let mut values = Vec::with_capacity(2 * self.columns());
        for bit in 0..2 {
            for col in 0..self.columns() {
                values.push(self.matrix[(bit, col)]);
            }
        }
        Leaf {
            axes: self.edge.into_iter().collect(),
            mask,
            values,
        }
    }

    fn fixed_bit(&self) -> Option<usize> {
        if self.edge.is_some() {
            return None;
        }
        if self.matrix[(1, 0)] == Complex64::ZERO {
            Some(0)
        } else if self.matrix[(0, 0)] == Complex64::ZERO {
            Some(1)
        } else {
            None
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

// A known input wire can stay independent even when the full gate is
// entangling. Only columns reachable from the two pending inputs matter.
fn fold_fixed_input(wires: &mut [Pending], a: usize, b: usize, gate: &Two) -> bool {
    let fixed = [wires[a].fixed_bit(), wires[b].fixed_bit()];
    for (side, wire, other) in [(0, a, b), (1, b, a)] {
        let Some(input) = fixed[side] else { continue };
        let index = |local: usize, partner: usize| {
            if side == 0 {
                2 * local + partner
            } else {
                2 * partner + local
            }
        };
        for output in 0..2 {
            let stays_fixed = (0..2)
                .filter(|&j| fixed[1 - side].is_none_or(|required| j == required))
                .all(|j| {
                    (0..2).all(|i| gate[(index(1 - output, i), index(input, j))] == Complex64::ZERO)
                });
            if stays_fixed {
                let block = One::from_fn(|i, j| gate[(index(output, i), index(input, j))]);
                wires[other].matrix = block * wires[other].matrix;
                if input != output {
                    wires[wire].matrix.swap_rows(0, 1);
                }
                return true;
            }
        }
    }
    false
}

// A local Pauli eigenket can stay independent even while its partner has
// an open bond. Inspect the operator blocks, without inferring a symmetry
// from cancellation in the resulting amplitudes.
fn fold_equatorial_input(wires: &mut [Pending], a: usize, b: usize, gate: &Two) -> bool {
    'candidate: for (wire, other, stride) in [(b, a, 1), (a, b, 2)] {
        let ket = &wires[wire];
        if ket.edge.is_some() {
            continue;
        }
        let zero = ket.matrix[(0, 0)];
        let one = ket.matrix[(1, 0)];
        let (phase, y_axis) = if one == zero {
            (Complex64::ONE, false)
        } else if one == -zero {
            (-Complex64::ONE, false)
        } else if one == Complex64::I * zero {
            (Complex64::I, true)
        } else if one == -Complex64::I * zero {
            (-Complex64::I, true)
        } else {
            continue;
        };
        // For each input/output of the partner, this 2x2 block must
        // commute with X or Y. Its action on [1, phase] is then scalar.
        let partner_stride = 3 - stride;
        let mut action = One::zeros();
        for i in 0..2 {
            for j in 0..2 {
                let (r, c) = (i * partner_stride, j * partner_stride);
                let diag = gate[(r, c)];
                let off = gate[(r, c + stride)];
                if gate[(r + stride, c + stride)] != diag
                    || gate[(r + stride, c)] != if y_axis { -off } else { off }
                {
                    continue 'candidate;
                }
                action[(i, j)] = diag + off * phase;
            }
        }
        wires[other].matrix = action * wires[other].matrix;
        return true;
    }
    false
}

pub(in crate::core) fn one_wire(circuit: &Circuit, op: &Operation) -> Option<One> {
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
            Some(pauli_power_matrix(&op.id, (*a).into()))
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

pub(in crate::core) fn two_wire(circuit: &Circuit, op: &Operation) -> Option<Two> {
    match (&op.id, op.params.as_slice()) {
        (Gate::CXPow | Gate::CYPow, [Param::Scalar(a)]) if a.is_finite() => {
            let mut m = Two::identity();
            m.fixed_view_mut::<2, 2>(2, 2)
                .copy_from(&pauli_power_matrix(&op.id, (*a).into()));
            Some(m)
        }
        (Gate::CX | Gate::CY | Gate::CZ | Gate::MOVE | Gate::SYC, []) => {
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
mod inverse;
pub(super) use boundary::peel;

pub(super) fn compile(circuit: &Circuit, depth: usize) -> Option<Vec<Leaf>> {
    let compiled = compile_skipping(circuit, depth, &mut Vec::new(), None);
    // Each wire contributes one output leaf. Product folding can already
    // eliminate the entire interaction network.
    if compiled
        .as_ref()
        .is_some_and(|leaves| leaves.len() <= circuit.num_qubits + 1)
    {
        return compiled;
    }
    let mut removed = inverse::cancelled(circuit, depth);
    if removed.is_empty() {
        return compiled;
    }
    compile_skipping(circuit, depth, &mut removed, None)
        .filter(|reduced| {
            compiled
                .as_ref()
                .is_none_or(|old| reduced.len() < old.len())
        })
        .or(compiled)
}

// Replay a borrowed authored gate on the wire numbers of a contracted cone.
pub(super) struct KetBuilder {
    wires: Vec<Pending>,
    leaves: Vec<Leaf>,
}

impl KetBuilder {
    pub(super) fn new(preps: impl Iterator<Item = QubitPrep>, leaf_capacity: usize) -> Self {
        Self {
            wires: preps.map(Pending::input).collect(),
            leaves: Vec::with_capacity(leaf_capacity),
        }
    }

    pub(super) fn apply(
        &mut self,
        circuit: &Circuit,
        op: &Operation,
        qubits: &[u32],
    ) -> Option<()> {
        let wires = &mut self.wires;
        let leaves = &mut self.leaves;
        if op.matrix.is_some() {
            return None;
        }
        match *qubits {
            [q] => {
                let p = wires.get_mut(q as usize)?;
                p.matrix = one_wire(circuit, op)? * p.matrix;
            }
            [a, b] => {
                let (a, b) = (a as usize, b as usize);
                if op.id == Gate::SWAP && op.params.is_empty() {
                    wires.swap(a, b);
                    return Some(());
                }
                if op.id == Gate::CX && op.params.is_empty() && fold_cx_input(wires, a, b) {
                    return Some(());
                }
                let gate = two_wire(circuit, op)?;
                if gate == Two::identity()
                    || fold_fixed_input(wires, a, b, &gate)
                    || fold_equatorial_input(wires, a, b, &gate)
                {
                    return Some(());
                }
                if leaves.len() + wires.len() >= MAX_LEAVES {
                    return None;
                }
                let (left, right) = (&wires[a], &wires[b]);
                let matrix = gate * left.matrix.kronecker(&right.matrix);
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
        Some(())
    }

    pub(super) fn finish(mut self) -> Vec<Leaf> {
        for (q, p) in self.wires.into_iter().enumerate() {
            self.leaves.push(p.output_leaf(1u128 << q));
        }
        self.leaves
    }
}

pub(super) fn compile_skipping(
    circuit: &Circuit,
    depth: usize,
    skip: &mut Vec<(usize, usize)>,
    window: Option<(&std::ops::Range<usize>, &[u32], u128)>,
) -> Option<Vec<Leaf>> {
    let width = circuit.num_qubits;
    if !(1..=128).contains(&width) || circuit.initial_state.is_some() {
        return None;
    }
    let preps = (0..width).map(|q| {
        circuit
            .initial_preps
            .get(q)
            .copied()
            .flatten()
            .unwrap_or(QubitPrep::Zero)
    });
    let mut builder = KetBuilder::new(preps, 0);
    for (step, column) in circuit.steps.get(..depth)?.iter().enumerate() {
        if let Some((range, local, _)) = window {
            if step == range.start {
                // End the incoming wire with <i|, then start the outgoing wire
                // in |o>. Their selectors are extra address bits, not circuit wires.
                if builder.leaves.len() + 2 * local.len() + width > MAX_LEAVES {
                    return None;
                }
                for (j, &q) in local.iter().enumerate() {
                    let wire = &mut builder.wires[q as usize];
                    builder.leaves.push(wire.output_leaf(1u128 << (width + j)));
                    let edge = 2 * builder.leaves.len();
                    builder.leaves.push(Leaf {
                        axes: vec![edge],
                        mask: 1u128 << (width + local.len() + j),
                        values: vec![
                            Complex64::ONE,
                            Complex64::ZERO,
                            Complex64::ZERO,
                            Complex64::ONE,
                        ],
                    });
                    *wire = Pending::identity(edge);
                }
            }
        }
        let mut occupied = 0u128;
        for (idx, op) in column.iter().enumerate() {
            for &q in &op.qubits {
                if q as usize >= width || occupied & (1u128 << q) != 0 {
                    return None;
                }
                occupied |= 1u128 << q;
            }
            if skip.last() == Some(&(step, idx)) {
                skip.pop();
                continue;
            }
            if let Some((range, _, mask)) = window {
                if range.contains(&step) && op.qubits.iter().any(|q| mask & (1u128 << q) != 0) {
                    if !op.qubits.iter().all(|q| mask & (1u128 << q) != 0) {
                        return None;
                    }
                    continue;
                }
            }
            builder.apply(circuit, op, op.qubits.as_slice())?;
        }
    }
    Some(builder.finish())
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
    fn equatorial_fold_preserves_both_partner_columns_and_complex_phase() {
        let z = Complex64::new(0.3, -0.7);
        for phase in [Complex64::ONE, -Complex64::ONE, Complex64::I, -Complex64::I] {
            for side in 0..2 {
                let mut wires = [Pending::identity(0), Pending::identity(1)];
                wires[side] = Pending::input(QubitPrep::Plus);
                wires[side]
                    .matrix
                    .set_column(0, &nalgebra::Vector2::new(z, phase * z));
                wires[1 - side].matrix = One::new(z, -z, z.conj(), z * Complex64::I);
                let stride = 2 - side;
                // Independent linear combination of I and the chosen Pauli
                // for each partner transition, including off-diagonal ones.
                let gate = Two::from_fn(|r, c| {
                    let block = 2 * ((r / (3 - stride)) % 2) + (c / (3 - stride)) % 2;
                    let v = Complex64::new(1. + block as f64, 2. - block as f64);
                    let (i, j) = ((r / stride) % 2, (c / stride) % 2);
                    if i == j {
                        v
                    } else if i == 1 && phase.im != 0. {
                        -v.conj()
                    } else {
                        v.conj()
                    }
                });
                let ket = wires[side].matrix;
                let expected = gate * wires[0].matrix.kronecker(&wires[1].matrix);
                let mut edited = gate;
                edited[(stride, stride)] += Complex64::from(1e-14);
                assert!(!fold_equatorial_input(&mut wires, 0, 1, &edited));
                wires[side].matrix[(1, 0)] += Complex64::from(1e-14);
                assert!(!fold_equatorial_input(&mut wires, 0, 1, &gate));
                wires[side].matrix = ket;
                assert!(fold_equatorial_input(&mut wires, 0, 1, &gate));
                assert!((expected - wires[0].matrix.kronecker(&wires[1].matrix)).norm() < 1e-13);
            }
        }
    }

    #[test]
    fn controlled_y_power_keeps_an_eigenwire_separate_until_its_rotation_changes() {
        let mut c = Circuit::new(3);
        c.initial_preps = vec![Some(QubitPrep::Plus), None, Some(QubitPrep::Minus)];
        c.steps = vec![
            vec![Operation::new(Gate::CX, vec![0, 1], vec![])],
            vec![Operation::new(Gate::SqrtZ, vec![2], vec![])],
            vec![Operation::new(Gate::CYPow, vec![1, 2], vec![0.31])],
        ];
        for edited in [false, true] {
            if edited {
                c.steps
                    .insert(2, vec![Operation::new(Gate::Rz, vec![2], vec![0.01])]);
            }
            let leaves = compile(&c, c.steps.len()).unwrap();
            assert_eq!(leaves.len(), 4 + usize::from(edited));
            let dense = c
                .run_readout_prefix(c.steps.len())
                .final_state_vector
                .unwrap();
            for (i, z) in dense.into_iter().enumerate() {
                assert!((amplitude(&leaves, i as u128) - widen(z)).norm() < 2e-6);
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
    fn reachable_gate_columns_preserve_entangled_partners_and_input_phases() {
        let circuit = Circuit::new(2);
        for id in [Gate::CY, Gate::CZ, Gate::FSim, Gate::MOVE] {
            let params = if id == Gate::FSim {
                vec![0.41, -0.29]
            } else {
                vec![]
            };
            let gate = two_wire(&circuit, &Operation::new(id.clone(), vec![0, 1], params)).unwrap();
            let mut hits = 0;
            for known_left in [None, Some(QubitPrep::Zero), Some(QubitPrep::One)] {
                for known_right in [None, Some(QubitPrep::Zero), Some(QubitPrep::One)] {
                    let mut wires = [Pending::identity(4), Pending::identity(5)];
                    for (wire, prep) in wires.iter_mut().zip([known_left, known_right]) {
                        if let Some(prep) = prep {
                            *wire = Pending::input(prep);
                            wire.matrix *= Complex64::I;
                        } else {
                            wire.matrix =
                                One::new(Complex64::I, 0.5.into(), (-0.5).into(), -Complex64::I);
                        }
                    }
                    let before = gate * wires[0].matrix.kronecker(&wires[1].matrix);
                    if fold_fixed_input(&mut wires, 0, 1, &gate) {
                        hits += 1;
                        assert_eq!(before, wires[0].matrix.kronecker(&wires[1].matrix));
                    } else if id == Gate::FSim
                        && matches!(
                            (known_left, known_right),
                            (Some(QubitPrep::One), Some(QubitPrep::Zero))
                                | (Some(QubitPrep::Zero), Some(QubitPrep::One))
                        )
                    {
                        assert!(
                            before
                                .column(0)
                                .iter()
                                .filter(|v| **v != Complex64::ZERO)
                                .count()
                                == 2
                        );
                    }
                }
            }
            assert!(hits > 0);
        }
    }

    #[test]
    fn fixed_inputs_survive_long_prefixes_and_tiny_mixing_still_creates_a_bond() {
        let mut c = Circuit::new(2);
        let gate = |theta| Operation::new(Gate::FSim, vec![0, 1], vec![theta, 0.41]);
        c.steps = vec![vec![gate(0.9)]; MAX_LEAVES + 1];
        let depth = c.steps.len();
        assert_eq!(compile(&c, depth).unwrap().len(), 2);
        c.initial_preps[0] = Some(QubitPrep::One);
        c.steps = vec![vec![gate(1e-15)]];
        let leaves = compile(&c, 1).unwrap();
        assert_eq!(leaves.len(), 3);
        let transferred = amplitude(&leaves, 2);
        assert!((transferred + Complex64::I * 1e-15).norm() < 1e-21);
    }

    #[test]
    fn controlled_pauli_powers_preserve_the_control_phase() {
        let c = Circuit::new(2);
        for gate in [Gate::CXPow, Gate::CYPow] {
            for exponent in [-1.5_f32, -0.37, 0., 0.25, 1., 2.] {
                let op = Operation::new(gate.clone(), vec![1, 0], vec![exponent]);
                let m = two_wire(&c, &op).unwrap();
                let angle = std::f64::consts::FRAC_PI_2 * f64::from(exponent);
                let (sin, cos) = angle.sin_cos();
                let phase = Complex64::from_polar(1., angle);
                let mut expected = Two::identity();
                expected[(2, 2)] = phase * cos;
                expected[(3, 3)] = phase * cos;
                let (upper, lower) = if gate == Gate::CYPow {
                    (-phase * sin, phase * sin)
                } else {
                    let v = -Complex64::I * phase * sin;
                    (v, v)
                };
                expected[(2, 3)] = upper;
                expected[(3, 2)] = lower;
                assert!((m - expected).norm() < 1e-14);
            }
        }
    }

    #[test]
    fn butterfly_prefix_matches_cirq_at_the_stored_angles() {
        // Independent complex128 tensor contractions from butterfly_reference.py.
        let mut c = crate::circuits::load_template("butterfly_scrambler_32").unwrap();
        let references = [
            [
                Complex64::new(1.1276413237512575e-6, 1.5511492435611738e-6),
                Complex64::new(5.886474454226244e-7, 1.0803491933814703e-6),
            ],
            [
                Complex64::new(9.194967606453666e-7, 2.154682450148461e-6),
                Complex64::new(-2.4213445772928725e-7, 7.161708568644547e-7),
            ],
        ];
        for (edit, expected) in references.into_iter().enumerate() {
            if edit == 1 {
                assert_eq!(c.steps[7][0].id, Gate::CXPow);
                c.steps[7][0].id = Gate::CYPow;
            }
            for (address, reference) in [0_u32, 0xa5124081].into_iter().zip(expected) {
                let batch = c
                    .amplitudes_prefix(12, &[crate::BasisIndex::from(address)])
                    .unwrap();
                let relative = (batch.amplitudes()[0] - reference).norm() / reference.norm();
                eprintln!(
                    "Cirq comparison {edit}/{address:x}: {:?} {relative:e}",
                    batch.method()
                );
                assert!(
                    relative < 1e-11,
                    "{:?}, {address:x}: {relative:e}",
                    batch.method()
                );
            }
        }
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
