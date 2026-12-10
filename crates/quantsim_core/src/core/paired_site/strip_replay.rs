//! Replay a product-input prefix in certified variable-width strips. A crossing
//! two-qubit operator is a sum of at most four products. Its product index can
//! be carried in the strip bond without a Schmidt truncation.
use super::{
    linear, strip_output, strip_plan::StripPlan, Circuit, Complex64, DMatrix, Gate, Operation,
    PairedSiteState, QubitPrep,
};
use crate::core::{product_state::z_eigenvalue, types::Param};

type Tensor = DMatrix<Complex64>;
type SiteOperator = [Complex64; 4];

pub(in crate::core) fn run(
    circuit: &Circuit,
    depth: usize,
    plan: &StripPlan,
) -> Option<PairedSiteState> {
    let tensors = evolve(circuit, depth, &plan.groups, &plan.ranks)?;
    strip_output::repack(
        &plan.groups,
        tensors,
        circuit.num_qubits,
        plan.workspace_bytes,
    )
}

pub(in crate::core) fn initial_site(circuit: &Circuit, group: &[usize]) -> Tensor {
    let mut values = vec![Complex64::ONE];
    let h = std::f64::consts::FRAC_1_SQRT_2;
    for &q in group {
        let (zero, one) = match circuit.initial_preps.get(q).copied().flatten() {
            Some(QubitPrep::One) => (0., 1.),
            Some(QubitPrep::Plus) => (h, h),
            Some(QubitPrep::Minus) => (h, -h),
            _ => (1., 0.),
        };
        let n = values.len();
        values.resize(n * 2, Complex64::ZERO);
        for i in 0..n {
            values[n + i] = values[i] * one;
            values[i] *= zero;
        }
    }
    Tensor::from_vec(values.len(), 1, values)
}

pub(in crate::core) fn matrix(circuit: &Circuit, op: &Operation) -> Option<Tensor> {
    let angle = || match op.params.as_slice() {
        [Param::Scalar(a)] => Some(f64::from(*a)),
        _ => None,
    };
    match op.id {
        Gate::H => {
            let h = Complex64::from(std::f64::consts::FRAC_1_SQRT_2);
            Some(Tensor::from_row_slice(2, 2, &[h, h, h, -h]))
        }
        Gate::Rz | Gate::ZPow => {
            let mut g = Tensor::identity(2, 2);
            if op.id == Gate::Rz {
                g[(1, 1)] = Complex64::from_polar(1., angle()? / 2.);
                g[(0, 0)] = g[(1, 1)].conj();
            } else {
                g[(1, 1)] = z_eigenvalue(angle()?);
            }
            Some(g)
        }
        Gate::CRz | Gate::CZPow => {
            let mut g = Tensor::identity(4, 4);
            g[(3, 3)] = if op.id == Gate::CRz {
                Complex64::from_polar(1., angle()?)
            } else {
                z_eigenvalue(angle()?)
            };
            Some(g)
        }
        _ => linear::gate_matrix(op, &circuit.registry),
    }
}

// The registry's first (most significant) matrix bit is the lower-numbered
// physical wire. Physical states inside a strip use group[0] as bit zero.
pub(in crate::core) fn local(
    t: &mut Tensor,
    width: usize,
    high: usize,
    low: Option<usize>,
    gate: &Tensor,
) {
    let left = t.nrows() >> width;
    let high = 1usize << high;
    let low = low.map_or(0, |bit| 1 << bit);
    let offsets = if low == 0 {
        [0, high, 0, 0]
    } else {
        [0, low, high, low | high]
    };
    let dim = gate.nrows();
    for physical in 0..1 << width {
        if physical & (high | low) != 0 {
            continue;
        }
        for r in 0..t.ncols() {
            for l in 0..left {
                let row = |i: usize| (physical | offsets[i]) * left + l;
                let mut input = [Complex64::ZERO; 4];
                for i in 0..dim {
                    input[i] = t[(row(i), r)];
                }
                for i in 0..dim {
                    t[(row(i), r)] = (0..dim).map(|j| gate[(i, j)] * input[j]).sum();
                }
            }
        }
    }
}

// U = sum B ⊗ P, or P ⊗ B. Equal blocks (including an identity gate's
// two identical diagonal blocks) share one term. Tiny entries remain present.
fn blocks(gate: &Tensor, transpose_sites: bool) -> Vec<(SiteOperator, SiteOperator)> {
    let mut terms: Vec<(SiteOperator, SiteOperator)> = Vec::new();
    for ij in 0..4 {
        let block = std::array::from_fn(|kl| {
            let (a, b) = if transpose_sites { (kl, ij) } else { (ij, kl) };
            gate[(2 * (a / 2) + b / 2, 2 * (a % 2) + b % 2)]
        });
        if block == [Complex64::ZERO; 4] {
            continue;
        }
        if let Some((selector, _)) = terms.iter_mut().find(|(_, stored)| *stored == block) {
            selector[ij] = Complex64::ONE;
        } else {
            let mut selector = [Complex64::ZERO; 4];
            selector[ij] = Complex64::ONE;
            terms.push((selector, block));
        }
    }
    if transpose_sites {
        for term in &mut terms {
            std::mem::swap(&mut term.0, &mut term.1);
        }
    }
    terms
}

fn applied(
    t: &Tensor,
    left: usize,
    mask: usize,
    op: &SiteOperator,
    physical: usize,
    l: usize,
    r: usize,
) -> Complex64 {
    let i = usize::from(physical & mask != 0);
    let row = (physical & !mask) * left + l;
    op[2 * i] * t[(row, r)] + op[2 * i + 1] * t[(row + mask * left, r)]
}

fn cross(
    a: &Tensor,
    b: &Tensor,
    widths: [usize; 2],
    bits: [usize; 2],
    gate: &Tensor,
    limit: usize,
) -> Option<(Tensor, Tensor)> {
    let [d, e] = widths.map(|w| 1usize << w);
    let [x, y] = bits.map(|w| 1usize << w);
    let left = a.nrows() / d;
    let bond = a.ncols();
    let right = b.ncols();
    let m = a.nrows();
    let n = e * right;
    let mut terms = blocks(gate, false);
    let other = blocks(gate, true);
    if other.len() < terms.len() {
        terms = other;
    }
    let expanded = bond * terms.len();
    let keep = expanded.min(m).min(n);
    if keep == 0 || keep > limit {
        return None;
    }

    if keep == expanded {
        let a_new = Tensor::from_fn(m, keep, |row, column| {
            let op = &terms[column / bond].0;
            applied(a, left, x, op, row / left, row % left, column % bond)
        });
        let b_new = Tensor::from_fn(keep * e, right, |row, r| {
            let index = row % keep;
            applied(
                b,
                bond,
                y,
                &terms[index / bond].1,
                row / keep,
                index % bond,
                r,
            )
        });
        return Some((a_new, b_new));
    }

    // One side is small enough to carry its complete physical basis as the
    // bond. Contract the two tensors, apply U in place, and restore the edge
    // with an identity. The joint matrix fits the larger certified site.
    let unfolded = nalgebra::DMatrixView::from_slice(b.as_slice(), bond, n);
    let mut pair = a * unfolded;
    for u in 0..d {
        if u & x != 0 {
            continue;
        }
        for v in 0..e {
            if v & y != 0 {
                continue;
            }
            for r in 0..right {
                for l in 0..left {
                    let index = |k: usize| ((u + (k / 2) * x) * left + l, r * e + v + (k % 2) * y);
                    let input: [_; 4] = std::array::from_fn(|k| pair[index(k)]);
                    for k in 0..4 {
                        pair[index(k)] = (0..4).map(|j| gate[(k, j)] * input[j]).sum();
                    }
                }
            }
        }
    }
    if keep == m {
        Some((
            Tensor::identity(m, m),
            pair.reshape_generic(nalgebra::Dyn(m * e), nalgebra::Dyn(right)),
        ))
    } else {
        Some((
            pair,
            Tensor::identity(n, n).reshape_generic(nalgebra::Dyn(n * e), nalgebra::Dyn(right)),
        ))
    }
}

fn evolve(
    circuit: &Circuit,
    depth: usize,
    groups: &[Vec<usize>],
    ranks: &[usize],
) -> Option<Vec<Tensor>> {
    if circuit.initial_state.is_some() || groups.is_empty() || ranks.len() + 1 != groups.len() {
        return None;
    }
    let mut sites = vec![None; circuit.num_qubits];
    for (i, group) in groups.iter().enumerate() {
        if !(1..=8).contains(&group.len()) {
            return None;
        }
        for (j, &wire) in group.iter().enumerate() {
            if sites.get_mut(wire)?.replace((i, j)).is_some() {
                return None;
            }
        }
    }
    if sites.iter().any(Option::is_none) {
        return None;
    }
    let mut tensors: Vec<_> = groups.iter().map(|g| initial_site(circuit, g)).collect();
    for op in circuit.steps.iter().take(depth).flatten() {
        if op.matrix.is_some() || op.id == Gate::Custom {
            return None;
        }
        let mut g = matrix(circuit, op)?;
        match op.qubits.as_slice() {
            [q] => {
                let (i, x) = sites[*q as usize]?;
                local(&mut tensors[i], groups[i].len(), x, None, &g);
            }
            [q, p] => {
                let (u, v) = if q < p { (q, p) } else { (p, q) };
                let (a, x) = sites[*u as usize]?;
                let (b, y) = sites[*v as usize]?;
                if a == b {
                    local(&mut tensors[a], groups[a].len(), x, Some(y), &g);
                    continue;
                }
                let (i, x, y) = if a < b {
                    (a, x, y)
                } else {
                    g.swap_rows(1, 2);
                    g.swap_columns(1, 2);
                    (b, y, x)
                };
                if a.abs_diff(b) != 1 {
                    return None;
                }
                let (lhs, rhs) = cross(
                    &tensors[i],
                    &tensors[i + 1],
                    [groups[i].len(), groups[i + 1].len()],
                    [x, y],
                    &g,
                    ranks[i],
                )?;
                tensors[i] = lhs;
                tensors[i + 1] = rhs;
            }
            _ => return None,
        }
    }
    Some(tensors)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossed_quantum_legs_and_both_physical_folds_match_dense_at_each_step() {
        let groups = vec![vec![4], vec![0, 5, 2, 6], vec![3, 1]];
        let ranks = [2, 4];
        let mut c = Circuit::new(7);
        c.initial_preps[1] = Some(QubitPrep::Plus);
        c.initial_preps[5] = Some(QubitPrep::Minus);
        c.initial_preps[6] = Some(QubitPrep::One);
        c.steps.push(
            (0..7)
                .map(|q| Operation::new(Gate::Ry, vec![q], vec![0.6 + 0.13 * q as f32]))
                .collect(),
        );
        for (gate, wires, params) in [
            (Gate::CX, vec![6, 0], vec![]),
            (Gate::FSim, vec![0, 4], vec![0.9, -0.71]),
            (Gate::CY, vec![4, 5], vec![]),
            (Gate::CX, vec![3, 2], vec![]),
            (Gate::FSim, vec![5, 1], vec![0.8, 0.3]),
            (Gate::CRz, vec![3, 0], vec![-1.7]),
            (Gate::CX, vec![0, 1], vec![]),
            (Gate::SqrtX, vec![1], vec![]),
            (Gate::CYPow, vec![6, 3], vec![0.23]),
        ] {
            c.steps.push(vec![Operation::new(gate, wires, params)]);
        }
        for depth in 0..=c.steps.len() {
            let tensors = evolve(&c, depth, &groups, &ranks).unwrap();
            let state = strip_output::repack(&groups, tensors, 7, 1 << 20).unwrap();
            let expected = c
                .run_prefix(depth, &Default::default())
                .final_state_vector
                .unwrap();
            for (x, z) in expected.iter().enumerate() {
                let actual = state.amplitude_wide(&x.into()).unwrap();
                let delta = (Complex64::new(z.re.into(), z.im.into()) - actual).norm();
                assert!(delta < 4e-7, "depth {depth}, address {x}, delta {delta}");
            }
        }
        assert!(evolve(&c, c.steps.len(), &groups, &[1, 1]).is_none());
    }
}
