//! A sufficient symmetry test for an angle-independent measurement
//! attaining the pure-state quantum Fisher matrix at regular points.
mod calibration;
mod inputs;
mod linear;
pub use linear::{BranchReadout, LinearParityPlan, ParityDiagnostic, ParityRecoveryPlan};
mod partition;
mod sampling;
pub use calibration::{CalibrationPlan, CalibrationProbe};
pub use partition::{JointParityPlan, ParityPartition};
pub use sampling::{
    ConditionalParitySampler, FactorPrecision, ParityEvent, ParityLookupCost, ParityOutputTable,
    ParitySampler, ParitySamplingPlan,
};
mod nuisance;
pub use nuisance::NuisanceClasses;
mod reference;
use super::{Bits, Frame, Gate, Result};
pub use inputs::ProbeSchedule;
pub use reference::ReferenceDesign;
use std::collections::BTreeMap;

/// One Walsh character of the output bits and its score coefficients
/// at zero parameters. Bit i of word k selects wire 64*k+i.
#[derive(Debug)]
pub struct ParityScore {
    mask: Vec<u64>,
    coefficients: Vec<(usize, f64)>,
}

impl ParityScore {
    pub fn mask(&self) -> &[u64] {
        &self.mask
    }

    /// Contributions to the log-probability derivative, multiplied by
    /// +1 for even measured parity and -1 for odd measured parity.
    pub fn coefficients(&self) -> &[(usize, f64)] {
        &self.coefficients
    }
}

/// A fixed endpoint measurement for |0> inputs and Pauli rotations
/// interleaved with Clifford gates. Apply the returned gates after the
/// circuit and measure in the computational basis. In the certified
/// family the resulting amplitudes are real up to a common phase for
/// every angle. Classical and pure-state quantum Fisher matrices agree
/// wherever all outcome probabilities are positive, including at zero.
///
/// The score rows are a sparse factorization of that matrix **at zero**.
/// Equality of matrices does not imply full rank or global identifiability.
#[derive(Debug)]
pub struct RealReadout {
    width: usize,
    params: usize,
    undo: Vec<Gate>,
    y_wires: Vec<usize>,
    scores: Vec<ParityScore>,
}

// Remove adjacent inverse pairs after omitting the rotations. General
// circuits retain a Clifford inverse, literal mirrors need none.
fn undo(gates: &[Gate]) -> Vec<Gate> {
    use Gate::*;
    let mut result = Vec::new();
    for g in gates.iter().rev() {
        let inverse = match g {
            Rotate { .. } => continue,
            S(i) => Sdg(*i),
            Sdg(i) => S(*i),
            _ => g.clone(),
        };
        let cancels = match (result.last(), g) {
            (Some(H(a)), H(b))
            | (Some(X(a)), X(b))
            | (Some(Y(a)), Y(b))
            | (Some(Z(a)), Z(b))
            | (Some(S(a)), S(b))
            | (Some(Sdg(a)), Sdg(b)) => a == b,
            (Some(Cx(a, b)), Cx(c, d))
            | (Some(Cz(a, b)), Cz(c, d))
            | (Some(Swap(a, b)), Swap(c, d)) => a == c && b == d,
            _ => false,
        };
        if cancels {
            result.pop();
        } else {
            result.push(inverse);
        }
    }
    result.shrink_to_fit();
    result
}

// Find a subset of wire columns whose XOR is the required phase mask.
// Track coefficients in a basis of at most one wire per pivot.
struct Columns {
    pivots: Vec<Option<(Bits, Bits)>>,
    wires: Vec<usize>,
}
fn columns(vectors: impl Iterator<Item = Bits>, m: usize) -> Columns {
    let mut pivots = vec![None; m + 1];
    let mut wires = vec![];
    for (i, col) in vectors.enumerate() {
        let mut x = col;
        let mut coeff = Bits::default();
        while let Some(p) = x.high() {
            if let Some((row, c)) = pivots[p] {
                x.xor(row);
                coeff.xor(c);
            } else {
                coeff.set(wires.len());
                wires.push(i);
                pivots[p] = Some((x, coeff));
                break;
            }
        }
    }
    Columns { pivots, wires }
}
fn solve(vectors: &[Bits], mut target: Bits, m: usize) -> Option<Vec<usize>> {
    let Columns { pivots, wires } = columns(vectors.iter().copied(), m);
    let mut coeff = Bits::default();
    while let Some(p) = target.high() {
        let (row, c) = pivots[p]?;
        target.xor(row);
        coeff.xor(c);
    }
    Some(coeff.ones().map(|k| wires[k]).collect())
}

fn axes(f: &Frame) -> Option<Vec<usize>> {
    let m = f.angles.len();
    let mut target = Bits::default();
    for j in 1..=m {
        if f.phase(j) & 1 == 0 {
            target.set(j);
        }
    }
    solve(f.flips(), target, m)
}
fn flip_masks(f: &Frame) -> Vec<Vec<u64>> {
    let width = f.flips().len();
    let m = f.angles.len();
    let mut masks = vec![vec![0u64; width.div_ceil(64)]; m];
    for (i, &col) in f.flips().iter().enumerate() {
        for j in col.ones() {
            masks[j - 1][i / 64] |= 1 << (i % 64);
        }
    }
    masks
}

impl RealReadout {
    /// Solve x_j dot v = 1 + phase_j (mod 2) for all nonzero-scale
    /// generators in the input Clifford frame. Ok(None) means this
    /// sufficient test found no basis. Other measurements may work.
    /// Uses the response planner's input limits, counting all nonzero
    /// rotations (at most 511) regardless of the original observable.
    pub fn design(width: usize, params: usize, gates: &[Gate]) -> Result<Option<Self>> {
        let f = Frame::generators(width, params, gates)?;
        let Some(y_wires) = axes(&f) else {
            return Ok(None);
        };
        let masks = flip_masks(&f);
        let mut grouped = BTreeMap::<Vec<u64>, BTreeMap<usize, f64>>::new();
        for (k, mask) in masks.into_iter().enumerate() {
            let count = y_wires
                .iter()
                .filter(|&&i| mask[i / 64] >> (i % 64) & 1 != 0)
                .count();
            // -i * i^phase * (-i)^count, from the generator's
            // action on |0> followed by the selected S-dagger gates.
            let phase = (f.phase(k + 1) + 3 + 3 * count) & 3;
            debug_assert!(phase & 1 == 0);
            let (slot, scale) = f.angles[k];
            let x = grouped.entry(mask).or_default().entry(slot).or_default();
            *x += if phase == 0 { scale } else { -scale };
            if !x.is_finite() {
                return Err("nonfinite score coefficient");
            }
        }
        let scores = grouped
            .into_iter()
            .map(|(mask, row)| ParityScore {
                mask,
                coefficients: row.into_iter().filter(|&(_, v)| v != 0.).collect(),
            })
            .collect();
        Ok(Some(Self {
            width,
            params,
            undo: undo(gates),
            y_wires,
            scores,
        }))
    }
    /// Inverse of the angle-free Clifford circuit, simplified by
    /// canceling adjacent inverses. May require entangling gates.
    pub fn undo(&self) -> &[Gate] {
        &self.undo
    }
    /// After undo, measure these wires in Y and the remaining wires in X.
    pub fn y_wires(&self) -> &[usize] {
        &self.y_wires
    }
    /// Gates to append before ordinary computational measurements.
    pub fn basis_change(&self) -> impl Iterator<Item = Gate> + '_ {
        self.undo
            .iter()
            .cloned()
            .chain(self.y_wires.iter().copied().map(Gate::Sdg))
            .chain((0..self.width).map(Gate::H))
    }
    /// Rows for distinct parities. Their coefficient outer products
    /// sum to the Fisher matrix at zero. The complete set of parities
    /// also determines the outcome probability at arbitrary angles.
    pub fn parities(&self) -> &[ParityScore] {
        &self.scores
    }
    /// Score at zero for a packed measured bit string.
    pub fn score(&self, shot: &[u64]) -> Result<Vec<f64>> {
        if shot.len() != self.width.div_ceil(64) {
            return Err("invalid shot width");
        }
        let mut out = vec![0.; self.params];
        for row in &self.scores {
            let odd = row
                .mask
                .iter()
                .zip(shot)
                .fold(0, |s, (&a, &b)| s ^ (a & b))
                .count_ones()
                & 1
                != 0;
            for &(j, v) in &row.coefficients {
                out[j] += if odd { -v } else { v };
            }
        }
        if out.iter().any(|x| !x.is_finite()) {
            return Err("nonfinite score");
        }
        Ok(out)
    }
}
