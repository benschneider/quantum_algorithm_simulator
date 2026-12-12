//! Lower two Z expectations to one charge-basis tensor network. Each internal
//! axis carries I, Z, |0><1| or |1><0|. Taking the adjoint exchanges the last
//! two labels. Only the final detector breaks that conjugation symmetry.
use super::{heap_bytes, Meter, Tensor, MAX_SOURCES};
use crate::core::{
    circuit::Circuit,
    compact::{local_one_wire_matrix, local_two_wire_matrix},
    types::{Gate, Operation, Param, QubitPrep},
};
use nalgebra::{Matrix2, Matrix4};
use num_complex::Complex64 as C;

type Mask = [[bool; 4]; 4];
const DIAGONAL: Mask = [
    [true, false, false, false],
    [false, true, false, false],
    [false, false, true, false],
    [false, false, false, true],
];
const STACK_BYTES: u64 = 16 * 1024;

// Matrix elements of the four charge-basis operators. The two diagonal
// operators have Hilbert-Schmidt norm sqrt(2), the other two have norm 1.
fn basis(label: usize, row: usize, col: usize) -> f64 {
    match (label, row, col) {
        (0, 0, 0) | (0, 1, 1) | (1, 0, 0) | (2, 0, 1) | (3, 1, 0) => 1.0,
        (1, 1, 1) => -1.0,
        _ => 0.0,
    }
}

fn dual_scale(label: usize) -> f64 {
    if label < 2 {
        0.5
    } else {
        1.0
    }
}

fn pair_basis(label: usize, row: usize, col: usize) -> f64 {
    basis(label / 4, row / 2, col / 2) * basis(label % 4, row % 2, col % 2)
}

fn conserving_interaction(op: &Operation) -> bool {
    matches!(op.id, Gate::FSim | Gate::CZ | Gate::CZPow | Gate::SWAP)
}

/// A number-conserving two-qubit gate preserves excitation difference. II and
/// ZZ are fixed; the double raising and lowering operators each span their
/// own charge sector. These are algebraic zeros independent of the angles.
fn interaction(
    circuit: &Circuit,
    op: &Operation,
    base: usize,
    meter: &mut Meter,
) -> Option<Tensor> {
    // 16 conjugations of a 4x4 operator (2 * 64 complex MACs each),
    // 256 support classifications, 52 projections with 16 entries each,
    // and allocation, indexing and writes.
    meter.charge(16_384)?;
    let unitary = if op.id == Gate::SWAP && op.params.is_empty() {
        Matrix4::from_fn(|row, col| C::from(f64::from(row == (col / 2 + 2 * (col % 2)))))
    } else {
        local_two_wire_matrix(circuit, op)?
    };
    let adjoint = unitary.adjoint();
    let mut tensor = Tensor {
        axes: vec![base, base + 1, base + 2, base + 3],
        values: vec![C::ZERO; 256],
        support: vec![0; 256],
    };
    let difference = |s: usize| [0i8, 0, -1, 1][s / 4] + [0i8, 0, -1, 1][s % 4];
    let singleton = |s: usize| matches!(s, 0 | 5 | 10 | 15);
    for input in 0..16 {
        let operator = Matrix4::from_fn(|r, c| C::from(pair_basis(input, r, c)));
        let evolved = unitary * operator * adjoint;
        for output in 0..16 {
            let allowed = if singleton(input) || singleton(output) {
                input == output
            } else {
                difference(input) == difference(output)
            };
            if allowed {
                let index = 16 * output + input;
                tensor.support[index] = 1;
                let mut sum = C::ZERO;
                for r in 0..4 {
                    for c in 0..4 {
                        sum += evolved[(r, c)] * pair_basis(output, r, c);
                    }
                }
                tensor.values[index] = sum * dual_scale(output / 4) * dual_scale(output % 4);
            }
        }
    }
    Some(tensor)
}

#[derive(Clone, Copy)]
struct Frame {
    matrix: Matrix2<C>,
    support: Mask,
}

impl Default for Frame {
    fn default() -> Self {
        Self {
            matrix: Matrix2::identity(),
            support: DIAGONAL,
        }
    }
}

impl Frame {
    fn push(&mut self, circuit: &Circuit, op: &Operation, meter: &mut Meter) -> Option<()> {
        meter.charge(512)?;
        self.matrix = local_one_wire_matrix(circuit, op)? * self.matrix;
        if matches!(op.id, Gate::Rz | Gate::ZPow | Gate::Z | Gate::SqrtZ) {
            return Some(());
        }
        // A quarter turn around the equator maps Z into the off-diagonal
        // plane. Finite small coefficients of other rotations remain present.
        let zero_zz = match (&op.id, op.params.as_slice()) {
            (Gate::H | Gate::SqrtX | Gate::SqrtY, []) => true,
            (Gate::XPow | Gate::YPow, [Param::Scalar(t)])
            | (Gate::PhasedXPow, [_, Param::Scalar(t)]) => t.abs() % 1.0 == 0.5,
            _ => false,
        };
        let prev = self.support;
        for (row, entries) in self.support.iter_mut().enumerate().skip(1) {
            for (column, value) in entries.iter_mut().enumerate() {
                *value = (1..4).any(|k| !(zero_zz && row == 1 && k == 1) && prev[k][column]);
            }
        }
        Some(())
    }

    fn transfer(self, meter: &mut Meter) -> Option<Map> {
        meter.charge(2_600)?;
        let mut values = Matrix4::zeros();
        for input in 0..4 {
            let operator = Matrix2::from_fn(|r, c| C::from(basis(input, r, c)));
            let evolved = self.matrix * operator * self.matrix.adjoint();
            for output in 0..4 {
                let mut sum = C::ZERO;
                for r in 0..2 {
                    for c in 0..2 {
                        sum += evolved[(r, c)] * basis(output, r, c);
                    }
                }
                values[(output, input)] = sum * dual_scale(output);
            }
        }
        Some(Map {
            values,
            support: self.support,
        })
    }
}

struct Map {
    values: Matrix4<C>,
    support: Mask,
}

impl Map {
    fn zero() -> Self {
        Self {
            values: Matrix4::zeros(),
            support: [[false; 4]; 4],
        }
    }

    fn preparation(&self, prep: QubitPrep) -> Self {
        // Coefficients of the input density operator in (I, Z, +, -).
        let coefficients = match prep {
            QubitPrep::Zero => [0.5, 0.5, 0.0, 0.0],
            QubitPrep::One => [0.5, -0.5, 0.0, 0.0],
            QubitPrep::Plus => [0.5, 0.0, 0.5, 0.5],
            QubitPrep::Minus => [0.5, 0.0, -0.5, -0.5],
        };
        let mut result = Self::zero();
        for output in 0..4 {
            for (i, &coefficient) in coefficients.iter().enumerate() {
                if coefficient != 0.0 && self.support[output][i] {
                    result.values[(0, output)] += self.values[(output, i)] * coefficient;
                    result.support[0][output] = true;
                }
            }
        }
        result
    }

    fn trace() -> Self {
        let mut trace = Self::zero();
        trace.values[(0, 0)] = 2.0.into();
        trace.support[0][0] = true;
        trace
    }

    fn read_z(&self) -> Self {
        let mut z = Self::zero();
        for j in 0..4 {
            z.values[(0, j)] = self.values[(1, j)] * 2.0;
            z.support[0][j] = self.support[1][j];
        }
        z
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Apply {
    Output,
    Input,
    Project,
}

fn apply(
    tensor: &mut Tensor,
    edge: usize,
    map: &Map,
    side: Apply,
    meter: &mut Meter,
) -> Option<()> {
    let pos = tensor.axes.iter().position(|&axis| axis == edge)?;
    let stride = 1 << (2 * (tensor.axes.len() - 1 - pos));
    let extent = if side == Apply::Project { 1 } else { 4 };
    let count = tensor.values.len() / 4 * extent;
    meter.charge(48 + count as u64 * 42)?;
    let mut values = vec![C::ZERO; count];
    let mut support = vec![0; count];
    for dest in 0..count {
        let base = dest / (stride * extent) * stride * 4 + dest % stride;
        let v = dest / stride % extent;
        for j in 0..4 {
            let (r, c) = if side == Apply::Input { (j, v) } else { (v, j) };
            let src = base + j * stride;
            if map.support[r][c] && tensor.support[src] != 0 {
                values[dest] += map.values[(r, c)] * tensor.values[src];
                support[dest] = 1;
            }
        }
    }
    if side == Apply::Project {
        tensor.axes.remove(pos);
    }
    tensor.values = values;
    tensor.support = support;
    Some(())
}

/// Only the union of the two backward cones survives the trace. The first
/// interaction encountered backwards must touch both outputs, so their Z
/// observables can be combined on a single terminal tensor.
fn cone<'a>(
    circuit: &'a Circuit,
    depth: usize,
    wires: [usize; 2],
    meter: &mut Meter,
) -> Option<(Vec<&'a Operation>, usize)> {
    let columns = circuit.steps.get(..depth)?;
    meter.charge(16 + 8 * depth as u64)?;
    let count = columns
        .iter()
        .try_fold(0usize, |n, step| n.checked_add(step.len()))?;
    let n = circuit.num_qubits;
    meter.space(STACK_BYTES + heap_bytes::<bool>(n) + heap_bytes::<&Operation>(count))?;
    meter.charge(n as u64)?;
    let mut active = vec![false; n];
    for &q in &wires {
        active[q] = true;
    }
    let mut gates = Vec::with_capacity(count);
    let mut interactions = 0;
    for step in columns.iter().rev() {
        for op in step.iter().rev() {
            meter.charge(24)?;
            if !op
                .qubits
                .iter()
                .any(|&q| active.get(q as usize) == Some(&true))
            {
                continue;
            }
            if op.matrix.is_some() || op.evolution.is_some() {
                return None;
            }
            match op.qubits.as_slice() {
                [_] => {}
                &[a, b] if a != b && conserving_interaction(op) => {
                    let pair = [a as usize, b as usize];
                    if interactions == 0 && !(pair == wires || pair == [wires[1], wires[0]]) {
                        return None;
                    }
                    *active.get_mut(pair[0])? = true;
                    *active.get_mut(pair[1])? = true;
                    interactions += 1;
                    if interactions > MAX_SOURCES {
                        return None;
                    }
                }
                _ => return None,
            }
            gates.push(op);
        }
    }
    (interactions > 0).then_some((gates, interactions))
}

pub(super) fn build(
    circuit: &Circuit,
    depth: usize,
    wires: &[usize],
    meter: &mut Meter,
) -> Option<Vec<Tensor>> {
    let &[a, b] = wires else { return None };
    let n = circuit.num_qubits;
    if a >= n || b >= n || a == b || circuit.initial_state.is_some() {
        return None;
    }
    let (gates, count) = cone(circuit, depth, [a, b], meter)?;
    // During lowering each interaction owns at most a 4^4 coefficient table.
    // One output detector is duplicated; one transform can coexist with its
    // input. Scratch matrices are fixed-sized and covered by the stack bound.
    let table = heap_bytes::<usize>(4) + heap_bytes::<C>(256) + heap_bytes::<u8>(256);
    let fixed = STACK_BYTES
        + heap_bytes::<&Operation>(gates.capacity())
        + heap_bytes::<Frame>(n)
        + heap_bytes::<Option<usize>>(n)
        + heap_bytes::<Tensor>(count);
    meter.space(fixed.checked_add(table.checked_mul(count as u64 + 2)?)?)?;
    meter.charge(64 * n as u64 + 64 * count as u64)?;
    let mut frames = vec![Frame::default(); n];
    let mut last = vec![None; n];
    let mut tensors = Vec::with_capacity(count);
    for op in gates.into_iter().rev() {
        meter.charge(50)?;
        if let &[q] = op.qubits.as_slice() {
            frames[q as usize].push(circuit, op, meter)?;
            continue;
        }
        let i = tensors.len();
        let base = 4 * i;
        let mut current = interaction(circuit, op, base, meter)?;
        for (leg, &q) in op.qubits.iter().enumerate() {
            let q = q as usize;
            let input = base + 2 + leg;
            let rotation = std::mem::take(&mut frames[q]).transfer(meter)?;
            if let Some(prior) = last[q] {
                // A link's basis change can go on either end. Alternate ends
                // so all rotations along a wire do not densify the same side.
                if i % 2 != 0 {
                    apply(&mut current, input, &rotation, Apply::Input, meter)?;
                } else {
                    apply(
                        &mut tensors[prior / 4],
                        prior,
                        &rotation,
                        Apply::Output,
                        meter,
                    )?;
                }
                let pos = current.axes.iter().position(|&axis| axis == input)?;
                current.axes[pos] = prior;
            } else {
                let prep = circuit
                    .initial_preps
                    .get(q)
                    .copied()
                    .flatten()
                    .unwrap_or(QubitPrep::Zero);
                apply(
                    &mut current,
                    input,
                    &rotation.preparation(prep),
                    Apply::Project,
                    meter,
                )?;
            }
            last[q] = Some(base + leg);
        }
        tensors.push(current);
    }
    let trace = Map::trace();
    for (q, &edge) in last.iter().enumerate() {
        if q != a && q != b {
            if let Some(e) = edge {
                apply(&mut tensors[e / 4], e, &trace, Apply::Project, meter)?;
            }
        }
    }
    let mut first = tensors.pop()?;
    let mut second = Tensor {
        axes: first.axes.clone(),
        values: first.values.clone(),
        support: first.support.clone(),
    };
    for q in [a, b] {
        let z = frames[q].transfer(meter)?.read_z();
        let edge = last[q]?;
        apply(
            &mut first,
            edge,
            if q == a { &z } else { &trace },
            Apply::Project,
            meter,
        )?;
        apply(
            &mut second,
            edge,
            if q == b { &z } else { &trace },
            Apply::Project,
            meter,
        )?;
    }
    meter.charge(16 * first.values.len() as u64)?;
    for (index, value) in first.values.iter_mut().enumerate() {
        *value += C::I * second.values[index];
        first.support[index] |= second.support[index];
    }
    tensors.push(first);
    Some(tensors)
}

#[cfg(test)]
mod tests {
    use super::*;

    // Enumerate all assignments to a small graph's shared charge labels.
    // This checks the lowering independently of the contraction optimizer.
    fn enumerate(tensors: &[Tensor]) -> [f64; 2] {
        let mut labels: Vec<_> = tensors
            .iter()
            .flat_map(|t| t.axes.iter().copied())
            .collect();
        labels.sort_unstable();
        labels.dedup();
        let mut sum = C::ZERO;
        for assignment in 0..4usize.pow(labels.len() as u32) {
            let mut term = C::ONE;
            for t in tensors {
                let mut index = 0;
                for axis in &t.axes {
                    let position = labels.binary_search(axis).unwrap();
                    index = index * 4 + ((assignment >> (2 * position)) & 3);
                }
                if t.support[index] == 0 {
                    term = C::ZERO;
                    break;
                }
                term *= t.values[index];
            }
            sum += term;
        }
        [0.5 * (1.0 - sum.re), 0.5 * (1.0 - sum.im)]
    }

    fn lower(c: &Circuit, pair: [usize; 2]) -> Option<Vec<Tensor>> {
        build(
            c,
            c.steps.len(),
            &pair,
            &mut Meter::new(2 << 20, 1_000_000_000),
        )
    }

    #[test]
    fn charge_detector_reads_both_outputs_in_caller_order() {
        let mut c = Circuit::new(2);
        c.initial_preps = vec![Some(QubitPrep::One), None];
        let angle = 0.39_f32;
        c.steps = vec![
            vec![Operation::new(Gate::FSim, vec![1, 0], vec![angle, 0.27])],
            vec![Operation::new(Gate::Rz, vec![0], vec![0.31])],
        ];
        let values = enumerate(&lower(&c, [1, 0]).unwrap());
        let (s, co) = f64::from(angle).sin_cos();
        assert!((values[0] - s * s).abs() < 1e-14);
        assert!((values[1] - co * co).abs() < 1e-14);
    }

    #[test]
    fn shared_charge_cone_agrees_with_dense_after_rotations_and_a_missing_bond() {
        let mut c = Circuit::new(4);
        c.initial_preps = vec![
            Some(QubitPrep::Plus),
            Some(QubitPrep::Minus),
            Some(QubitPrep::One),
        ];
        c.steps = vec![
            vec![Operation::new(Gate::FSim, vec![0, 2], vec![0.31, 0.19])],
            vec![Operation::new(Gate::XPow, vec![0], vec![0.5])],
            vec![Operation::new(Gate::FSim, vec![1, 0], vec![-0.37, 0.2])],
            vec![Operation::new(Gate::PhasedXPow, vec![1], vec![-0.37, -0.5])],
            vec![Operation::new(Gate::FSim, vec![2, 1], vec![0.53, 0.17])],
            vec![Operation::new(Gate::YPow, vec![2], vec![0.24])],
        ];
        for _ in 0..2 {
            let dense = c.run(&Default::default()).final_probabilities;
            let pair = [2, 1];
            let values = enumerate(&lower(&c, pair).unwrap());
            for (q, actual) in pair.into_iter().zip(values) {
                let expected: f64 = dense
                    .iter()
                    .enumerate()
                    .filter(|(word, _)| word & (1 << q) != 0)
                    .map(|(_, p)| f64::from(*p))
                    .sum();
                assert!(
                    (actual - expected).abs() < 1e-6,
                    "q{q}: {actual} versus {expected}"
                );
            }
            c.steps[0].clear();
        }
        assert!(lower(&c, [0, 2]).is_none());
        c.steps[4][0] = Operation::new(Gate::CX, vec![2, 1], vec![]);
        assert!(lower(&c, [2, 1]).is_none());
    }

    #[test]
    fn oversized_cone_stops_before_building_gate_tables() {
        let mut c = Circuit::new(2);
        c.steps =
            vec![vec![Operation::new(Gate::FSim, vec![0, 1], vec![0.1, 0.2])]; MAX_SOURCES + 1];
        let mut meter = Meter::new(2 << 20, 1_000_000_000);
        assert!(build(&c, c.steps.len(), &[0, 1], &mut meter).is_none());
        // Only the reverse scan and its list of operation references were live.
        assert!(meter.peak < 32 * 1024);
        assert!(meter.used < 100 * (MAX_SOURCES + 1) as u64);
    }
}
