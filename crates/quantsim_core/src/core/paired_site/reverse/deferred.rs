//! Differentiate a bounded product of exact CZ projectors on open MPS sites.
use super::*;
use std::collections::HashMap;

// Each crossing contributes a binary operator-Schmidt index to one MPS bond.
// This bound limits intermediate dimensions without dropping any state entries.
const MAX_DEFERRED_BOND: usize = 8;

pub(super) fn eligible(steps: &[Step], sites: usize) -> bool {
    let mut bonds = vec![1; sites - 1];
    let mut crosses = false;
    for step in steps {
        match step {
            Step::LegCz(w) => {
                crosses = true;
                bonds[w.site] *= 2;
                if bonds[w.site] > MAX_DEFERRED_BOND {
                    return false;
                }
            }
            Step::Unitary(Location::Leg(_), _, _) => return false,
            _ => {}
        }
    }
    crosses
}

// CZ = |0⟩⟨0| ⊗ I + |1⟩⟨1| ⊗ Z. Expand (bond, sector) on this cut;
// each matrix has shape (physical * left_bond, right_bond). Backpropagation
// uses the adjoints of these two local linear maps, independent of MPS gauge.
fn controlled_z(sites: &mut [Matrix], wire: Wire, adjoint: bool) {
    let (prefix, suffix) = sites.split_at_mut(wire.site + 1);
    let left = &mut prefix[wire.site];
    let right = &mut suffix[0];
    let left_bond = left.nrows() / 4;
    let bond = if adjoint {
        left.ncols() / 2
    } else {
        left.ncols()
    };
    let sector = |physical: usize| (physical >> wire.bit) & 1;
    if adjoint {
        let projected = Matrix::from_fn(left.nrows(), bond, |row, col| {
            left[(row, col + sector(row / left_bond) * bond)]
        });
        let combined = Matrix::from_fn(4 * bond, right.ncols(), |row, col| {
            let physical = row / bond;
            let first = physical * 2 * bond + row % bond;
            if sector(physical) == 0 {
                right[(first, col)] + right[(first + bond, col)]
            } else {
                right[(first, col)] - right[(first + bond, col)]
            }
        });
        *left = projected;
        *right = combined;
    } else {
        let projected = Matrix::from_fn(left.nrows(), 2 * bond, |row, col| {
            if col / bond == sector(row / left_bond) {
                left[(row, col % bond)]
            } else {
                Complex64::ZERO
            }
        });
        let expanded = Matrix::from_fn(8 * bond, right.ncols(), |row, col| {
            let physical = row / (2 * bond);
            let value = right[(physical * bond + row % bond, col)];
            if (row / bond) & 1 != 0 && sector(physical) != 0 {
                -value
            } else {
                value
            }
        });
        *left = projected;
        *right = expanded;
    }
}

fn apply(step: &Step, sites: &mut [Matrix], params: &[f64], inverse: bool) {
    match step {
        Step::LegCz(w) => controlled_z(sites, *w, inverse),
        Step::Unitary(loc, f, a) => {
            let g = if inverse { a } else { f };
            match loc {
                Location::One(w) => ColumnMps::apply_one_to(&mut sites[w.site], w.bit, g),
                Location::Rung(i) => ColumnMps::apply_rung_to(&mut sites[*i], g),
                Location::Leg(_) => unreachable!("preflight rejects general leg gates"),
            }
        }
        Step::Rotations(rotations) => {
            for &(idx, w) in rotations {
                ColumnMps::apply_one_to(&mut sites[w.site], w.bit, &ry(params[idx], inverse));
            }
        }
    }
}

// Seed each final site with the contraction of H|ψ⟩ against every other
// bra site. Its overlap with that site's tangent gives the energy variation.
fn site_derivatives(ket: &[Matrix], action: &[Matrix]) -> Vec<Matrix> {
    let mut suffixes = vec![Matrix::identity(1, 1)];
    for i in (1..ket.len()).rev() {
        let joined = &action[i] * suffixes.last().unwrap();
        suffixes.push(overlap::unfold(&joined) * overlap::unfold(&ket[i]).adjoint());
    }
    let mut left = Matrix::identity(1, 1);
    let mut result = Vec::with_capacity(ket.len());
    for (site, (psi, hpsi)) in ket.iter().zip(action).enumerate() {
        let absorbed = overlap::absorb_left(&left, hpsi);
        result.push(&absorbed * suffixes.pop().unwrap());
        if site + 1 < ket.len() {
            left = psi.ad_mul(&absorbed);
        }
    }
    result
}

pub(super) fn evaluate(
    plan: &MpsReversePlan,
    params: &[f64],
) -> Result<(f64, Vec<f64>), &'static str> {
    let mut zero = Matrix::zeros(4, 1);
    zero[(0, 0)] = Complex64::ONE;
    let mut ket = vec![zero; plan.sites];
    let mut inputs = Vec::new();
    for step in &plan.steps {
        if let Step::Rotations(rotations) = step {
            let mut layer_inputs = HashMap::with_capacity(rotations.len().min(ket.len()));
            for (_, w) in rotations {
                layer_inputs
                    .entry(w.site)
                    .or_insert_with(|| ket[w.site].clone());
            }
            inputs.push(layer_inputs);
        }
        apply(step, &mut ket, params, false);
    }
    let mut norm = Matrix::identity(1, 1);
    for site in &ket {
        norm = site.ad_mul(&overlap::absorb_left(&norm, site));
    }
    // The CZ tensors need not be isometric; contract the complete norm.
    let norm_squared = norm[(0, 0)].re;
    let mut dual = site_derivatives(&ket, &plan.action.apply_to_tensors(&ket)?);
    let energy = plan.constant + ket[0].dotc(&dual[0]).re / norm_squared;
    let mut gradient = vec![0.; params.len()];
    for step in plan.steps.iter().rev() {
        if inputs.is_empty() {
            break;
        }
        apply(step, &mut dual, params, true);
        if let Step::Rotations(rotations) = step {
            let primal = inputs.pop().unwrap();
            for &(idx, w) in rotations {
                let a = &primal[&w.site];
                let d = &dual[w.site];
                gradient[idx] = overlap::site_ry_derivative(a, d, w.bit) / norm_squared;
            }
        }
    }
    Ok((energy, gradient))
}
