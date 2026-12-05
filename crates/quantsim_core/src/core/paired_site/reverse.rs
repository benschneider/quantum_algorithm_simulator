//! Reverse-mode differentiation of local unitary circuits on paired MPS sites.
use super::expectations::VacuumTerm;
use super::{ColumnMps, LocalExpectationPlan, LocalPauliAction, LocalPauliTerm};
use nalgebra::DMatrix;
use num_complex::Complex64;
use std::{collections::HashSet, sync::OnceLock};

mod active_wires;
mod cones;
mod deferred;
mod diagonal;
mod one_angle;
mod overlap;
mod vacuum;

type Matrix = DMatrix<Complex64>;

enum Method<'a> {
    Vacuum(f64, &'a [Complex64]),
    One(f64, &'a [Complex64], &'a [VacuumTerm], usize),
    Active(f64, &'a [VacuumTerm], active_wires::ActiveSpace),
    Cones(&'a cones::ConePlan),
    Deferred,
    Canonical,
}

impl Method<'_> {
    fn name(&self) -> &'static str {
        match self {
            Self::Vacuum(..) => "vacuum",
            Self::One(..) => "one-angle",
            Self::Active(..) => "active-wires",
            Self::Cones(..) => "observable-cones",
            Self::Deferred => "deferred-cz",
            Self::Canonical => "canonical-mps",
        }
    }
}

/// Wires are logical indices in the supplied layout. Each Ry takes the next
/// independent angle in circuit order. Two-wire matrices use |first, second⟩.
#[derive(Clone, Debug)]
pub enum MpsReverseGate {
    Ry(usize),
    One(usize, Matrix),
    Two(usize, usize, Matrix),
    Cz(usize, usize),
}

#[derive(Debug, Clone, Copy)]
struct Wire {
    site: usize,
    bit: usize,
}

impl Wire {
    fn index(self) -> usize {
        2 * self.site + self.bit
    }
}

#[derive(Debug)]
enum Location {
    One(Wire),
    Rung(usize),
    Leg(Wire),
}

#[derive(Debug)]
enum Step {
    Rotations(Vec<(usize, Wire)>),
    Unitary(Location, Matrix, Matrix),
    LegCz(Wire),
}

fn ry(angle: f64, adjoint: bool) -> Matrix {
    let (sin, cos) = ((if adjoint { -angle } else { angle }) * 0.5).sin_cos();
    Matrix::from_row_slice(2, 2, &[cos.into(), (-sin).into(), sin.into(), cos.into()])
}

impl Step {
    fn apply(
        &self,
        state: &mut ColumnMps,
        params: &[f64],
        inverse: bool,
    ) -> Result<(), &'static str> {
        match self {
            Self::Rotations(gates) => {
                // These rotations commute, including repeated Ry on one wire.
                for &(index, w) in gates {
                    state.apply_one(w.site, w.bit, &ry(params[index], inverse));
                }
            }
            Self::Unitary(loc, forward, adjoint) => {
                let gate = if inverse { adjoint } else { forward };
                match loc {
                    Location::One(w) => state.apply_one(w.site, w.bit, gate),
                    Location::Rung(site) => state.apply_rung(*site, gate),
                    Location::Leg(w) => state.apply_leg(w.site, w.bit, gate)?,
                }
            }
            Self::LegCz(w) => state.apply_leg_cz_left(w.site, w.bit)?,
        }
        Ok(())
    }
}

fn unitary(loc: Location, mat: &Matrix, flip: bool) -> Result<Step, &'static str> {
    let size = if matches!(loc, Location::One(_)) {
        2
    } else {
        4
    };
    if mat.shape() != (size, size)
        || !mat.iter().all(|z| z.norm_sqr() <= 1. + 1e-12)
        || (mat.adjoint() * mat - Matrix::identity(size, size)).norm() > 1e-12
    {
        return Err("expected a finite unitary of the specified gate size");
    }
    let mat = if flip {
        let swap = [0, 2, 1, 3];
        Matrix::from_fn(4, 4, |i, j| mat[(swap[i], swap[j])])
    } else {
        mat.clone()
    };
    let adjoint = mat.adjoint();
    Ok(Step::Unitary(loc, mat, adjoint))
}

/// A compiled circuit and weighted sum of local Pauli terms. Each evaluation
/// starts in the all-zero state. Bounded CZ expansions carry the two projector
/// sectors explicitly. Other circuits use uncapped bonds with the usual QR
/// roundoff tolerance. At zero rotation, number-preserving fixed gates allow
/// the reverse pass to contract just the single-excitation sector. With diagonal fixed gates,
/// a bounded active-wire space can represent each derivative using only the
/// rotated wires and at most one extra wire. Admission accounts for both the
/// spectator-row storage and the number of rotations mixing those rows.
/// When a small backward light cone suffices for each local Pauli, the plan
/// can instead evaluate dense local adjoints and sum their gradients.
/// Gates may act within a site or along a neighboring leg.
/// The identity coefficient contributes only to the energy.
#[derive(Debug)]
pub struct MpsReversePlan {
    sites: usize,
    parameters: usize,
    defer_cz: bool,
    fixed_gates_monomial: bool,
    steps: Vec<Step>,
    action: LocalPauliAction,
    vacuum_elements: Option<(f64, Vec<Complex64>)>,
    diagonal_terms: Option<Vec<VacuumTerm>>,
    cone_terms: Vec<(LocalPauliTerm, f64)>,
    cones: OnceLock<Option<cones::ConePlan>>,
    gate_count: usize,
    cone_work_budget: usize,
    constant: f64,
}

impl MpsReversePlan {
    pub fn new(
        layout: &[[usize; 2]],
        gates: &[MpsReverseGate],
        terms: &[LocalPauliTerm],
        weights: &[f64],
        constant: f64,
    ) -> Result<Self, &'static str> {
        if !constant.is_finite() {
            return Err("expected a finite constant");
        }
        let observable = LocalExpectationPlan::new(layout, terms)?;
        let action = observable.weighted_action(weights)?;
        let mut wires = vec![Wire { site: 0, bit: 0 }; layout.len() * 2];
        for (site, pair) in layout.iter().enumerate() {
            for (bit, &q) in pair.iter().enumerate() {
                wires[q] = Wire { site, bit };
            }
        }
        let wire = |q: usize| wires.get(q).copied().ok_or("invalid gate wire");
        let mut steps = Vec::new();
        let mut rotations = Vec::new();
        let mut fixed = Vec::new();
        let mut fixed_wires = HashSet::new();
        let mut parameters = 0;
        // Delay fixed single-wire gates so independent rotations share one
        // pair of overlap sweeps. Flush before crossing a dependency.
        let flush = |steps: &mut Vec<Step>,
                     rotations: &mut Vec<_>,
                     fixed: &mut Vec<Step>,
                     fixed_wires: &mut HashSet<usize>| {
            if !rotations.is_empty() {
                steps.push(Step::Rotations(std::mem::take(rotations)));
            }
            steps.append(fixed);
            fixed_wires.clear();
        };
        for gate in gates {
            match gate {
                MpsReverseGate::Ry(q) => {
                    if fixed_wires.contains(q) {
                        flush(&mut steps, &mut rotations, &mut fixed, &mut fixed_wires);
                    }
                    rotations.push((parameters, wire(*q)?));
                    parameters += 1;
                }
                MpsReverseGate::One(q, mat) => {
                    fixed.push(unitary(Location::One(wire(*q)?), mat, false)?);
                    fixed_wires.insert(*q);
                }
                MpsReverseGate::Two(a, b, _) | MpsReverseGate::Cz(a, b) => {
                    flush(&mut steps, &mut rotations, &mut fixed, &mut fixed_wires);
                    let (a, b) = (wire(*a)?, wire(*b)?);
                    let (loc, flip) = if a.site == b.site && a.bit != b.bit {
                        (Location::Rung(a.site), a.bit == 1)
                    } else if a.site.abs_diff(b.site) == 1 && a.bit == b.bit {
                        (
                            Location::Leg(if a.site < b.site { a } else { b }),
                            a.site > b.site,
                        )
                    } else {
                        return Err("two-wire gate must act on a rung or neighboring leg");
                    };
                    let step = match (gate, loc) {
                        (MpsReverseGate::Two(_, _, mat), loc) => unitary(loc, mat, flip)?,
                        (_, Location::Leg(w)) => Step::LegCz(w),
                        (_, loc) => {
                            let mut cz = Matrix::identity(4, 4);
                            cz[(3, 3)] = -Complex64::ONE;
                            unitary(loc, &cz, false)?
                        }
                    };
                    steps.push(step);
                }
            }
        }
        flush(&mut steps, &mut rotations, &mut fixed, &mut fixed_wires);
        let defer_cz = deferred::eligible(&steps, layout.len());
        // The canonical adjoint checkpoints the entire MPS and contracts every
        // site for each rotation group. Charge this work even when the group
        // contains a single rotation. These weights are in estimated local
        // amplitude visits, calibrated against the chain and ladder sweep.
        let mut cone_work_budget = gates.len().saturating_mul(1024);
        if !defer_cz {
            let groups = steps
                .iter()
                .filter(|s| matches!(s, Step::Rotations(_)))
                .count();
            let site_visits = groups.saturating_mul(layout.len());
            cone_work_budget = cone_work_budget.saturating_add(site_visits.saturating_mul(256));
        }
        let vacuum_elements = vacuum::eligible(&steps).then(|| observable.vacuum_elements(weights));
        let diagonal_terms = (vacuum_elements.is_some() && diagonal::eligible(&steps))
            .then(|| observable.vacuum_terms(weights));
        let fixed_gates_monomial = defer_cz
            && steps.iter().all(|step| match step {
                Step::Unitary(_, gate, _) => gate.column_iter().all(|col| {
                    col.iter()
                        .filter(|&&entry| entry != Complex64::ZERO)
                        .count()
                        == 1
                }),
                _ => true,
            });
        let cone_terms = terms
            .iter()
            .zip(weights)
            .filter(|(_, w)| **w != 0.)
            .map(|(&term, &weight)| {
                use LocalPauliTerm::{One, Two};
                let physical = match term {
                    One(a, op) => One(wires[a].index(), op),
                    Two(a, p, b, q) => Two(wires[a].index(), p, wires[b].index(), q),
                };
                (physical, weight)
            })
            .collect();
        Ok(Self {
            cone_terms,
            cones: OnceLock::new(),
            gate_count: gates.len(),
            cone_work_budget,
            sites: layout.len(),
            defer_cz,
            fixed_gates_monomial,
            parameters,
            steps,
            action,
            vacuum_elements,
            diagonal_terms,
            constant,
        })
    }

    // Basis permutations and Ry(kπ) preserve a product basis state. Canonical
    // MPS can keep its bonds at one while computing every derivative.
    fn uses_deferred(&self, params: &[f64]) -> bool {
        self.defer_cz
            && !(self.fixed_gates_monomial
                && params
                    .iter()
                    .all(|angle| *angle % std::f64::consts::PI == 0.))
    }

    // Express both estimates in amplitude visits. The limit on dense cone work
    // scales with the circuit being replaced, even for a broad observable list.
    fn cone_plan(&self, budget: usize) -> Option<&cones::ConePlan> {
        let n = 2 * self.sites;
        let candidate = self.cones.get_or_init(|| {
            cones::ConePlan::compile(n, &self.steps, &self.cone_terms)
                .filter(|plan| plan.max_width() < n)
        });
        candidate.as_ref().filter(|plan| plan.work() <= budget)
    }

    fn method(&self, params: &[f64]) -> Result<Method<'_>, &'static str> {
        if params.len() != self.parameters || !params.iter().all(|x| x.is_finite()) {
            return Err("expected one finite angle per Ry");
        }
        if let Some((diagonal, singles)) = &self.vacuum_elements {
            let mut active = params.iter().enumerate().filter(|(_, x)| **x != 0.);
            let Some((index, _)) = active.next() else {
                return Ok(Method::Vacuum(*diagonal, singles));
            };
            if let Some(terms) = &self.diagonal_terms {
                if active.next().is_none() {
                    return Ok(Method::One(*diagonal, singles, terms, index));
                }
                if let Some(space) = active_wires::ActiveSpace::discover(self, params) {
                    let work = space.work(self.parameters, self.gate_count);
                    // Avoid planning every term on the inexpensive sparse path.
                    if work > self.cone_terms.len().saturating_mul(32) {
                        if let Some(plan) = self.cone_plan(work / 3) {
                            return Ok(Method::Cones(plan));
                        }
                    }
                    return Ok(Method::Active(*diagonal, terms, space));
                }
            }
        }
        if let Some(plan) = self.cone_plan(self.cone_work_budget) {
            return Ok(Method::Cones(plan));
        }
        Ok(if self.uses_deferred(params) {
            Method::Deferred
        } else {
            Method::Canonical
        })
    }

    /// Report the method selected for this parameter point. Discovers and caches
    /// observable cones on the same conditions as `evaluate`.
    pub fn evaluation_method(&self, params: &[f64]) -> Result<&'static str, &'static str> {
        Ok(self.method(params)?.name())
    }

    /// Return the normalized energy and one derivative per authored Ry, in input order.
    pub fn evaluate(&self, params: &[f64]) -> Result<(f64, Vec<f64>), &'static str> {
        match self.method(params)? {
            Method::Vacuum(diagonal, singles) => Ok((
                self.constant + diagonal,
                vacuum::derivatives(&self.steps, singles, params.len()),
            )),
            Method::One(diagonal, singles, terms, index) => Ok(one_angle::evaluate(
                self,
                terms,
                diagonal,
                singles,
                index,
                params[index],
            )),
            Method::Active(diagonal, terms, space) => {
                Ok(space.evaluate(self, terms, diagonal, params))
            }
            Method::Cones(plan) => Ok(plan.evaluate(&self.steps, params, self.constant)),
            Method::Deferred => deferred::evaluate(self, params),
            Method::Canonical => self.evaluate_canonical(params),
        }
    }

    fn evaluate_canonical(&self, params: &[f64]) -> Result<(f64, Vec<f64>), &'static str> {
        let mut ket = ColumnMps::new(self.sites);
        let mut inputs = Vec::new();
        for step in &self.steps {
            if matches!(step, Step::Rotations(_)) {
                inputs.push(ket.clone());
            }
            step.apply(&mut ket, params, false)?;
        }
        let mut dual = self.action.apply(&ket)?;
        let mut gradient = vec![0.; params.len()];
        // A vanishing dual has zero derivatives and cannot undergo a two-site QR.
        if dual.is_zero() {
            return Ok((self.constant, gradient));
        }
        // Unitary evolution preserves norm. Correct the common scale of the
        // contractions for roundoff in the prepared state.
        let norm_squared = ket.squared_norm();
        let energy = self.constant + overlap::overlap_real(&ket, &dual) / norm_squared;
        let mut environments = overlap::Environments::new(self.sites);
        for step in self.steps.iter().rev() {
            if inputs.is_empty() {
                break;
            }
            step.apply(&mut dual, params, true)?;
            environments.invalidate(step);
            if let Step::Rotations(gates) = step {
                environments.write_derivatives(
                    &inputs.pop().unwrap(),
                    &dual,
                    gates,
                    norm_squared,
                    &mut gradient,
                );
            }
        }
        Ok((energy, gradient))
    }
}

#[cfg(test)]
mod one_angle_tests;
#[cfg(test)]
mod tests;
