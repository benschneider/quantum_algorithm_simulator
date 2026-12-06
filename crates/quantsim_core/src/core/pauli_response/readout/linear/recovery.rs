//! Infer a target parity error from violated affine output constraints.
use super::{LinearParityPlan, Result};

fn dot(a: &[u64], b: &[u64]) -> usize {
    (a.iter()
        .zip(b)
        .fold(0, |v, (x, y)| v ^ (x & y))
        .count_ones()
        & 1) as usize
}

fn bit(a: &[u64], j: usize) -> bool {
    a[j / 64] >> (j % 64) & 1 != 0
}

fn valid(mask: &[u64], n: usize) -> bool {
    mask.len() == n.div_ceil(64) && (n.is_multiple_of(64) || mask[n / 64] >> (n % 64) == 0)
}

fn syndrome(checks: &[Vec<u64>], x: &[u64]) -> usize {
    checks
        .iter()
        .enumerate()
        .fold(0, |s, (j, c)| s | (dot(c, x) << j))
}

// Echelonize the span of the output columns. Back substitution with
// one free variable set at a time gives a basis for its annihilator.
fn checks(
    plan: &LinearParityPlan,
    other: Option<&LinearParityPlan>,
    max_states: usize,
) -> Result<Vec<Vec<u64>>> {
    let n = plan.outputs;
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; n];
    let delta = other.map(|b| {
        plan.offset()
            .iter()
            .zip(b.offset())
            .map(|(x, y)| x ^ y)
            .collect::<Vec<u64>>()
    });
    for col in std::iter::once(plan)
        .chain(other)
        .flat_map(|p| p.basis().iter().flatten())
        .chain(delta.iter())
    {
        let mut x = col.clone();
        for (j, p) in pivots.iter_mut().enumerate() {
            if !bit(&x, j) {
                continue;
            }
            if let Some(v) = p {
                for (a, b) in x.iter_mut().zip(v) {
                    *a ^= *b;
                }
            } else {
                *p = Some(x);
                break;
            }
        }
    }
    let free = pivots.iter().filter(|v| v.is_none()).count();
    let size = 1usize
        .checked_shl(free as u32)
        .ok_or("too many parity checks")?;
    if size > max_states || size > isize::MAX as usize / 16 {
        return Err("recovery syndrome budget exhausted");
    }
    let mut out = vec![];
    for (i, p) in pivots.iter().enumerate() {
        if p.is_some() {
            continue;
        }
        let mut x = vec![0; n.div_ceil(64)];
        x[i / 64] |= 1 << (i % 64);
        for (j, v) in pivots.iter().enumerate().rev() {
            if let Some(v) = v {
                if dot(v, &x) != 0 {
                    x[j / 64] |= 1 << (j % 64)
                }
            }
        }
        out.push(x);
    }
    Ok(out)
}

/// Individual measurement and its correction. Bit j in syndrome means
/// check j disagreed with its fixed ideal value. A nonzero syndrome
/// can arise from readout noise or from a change in the ideal support.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ParityDiagnostic {
    pub raw: bool,
    pub corrected: bool,
    pub syndrome: usize,
}

/// Classical postprocessing of a packed noisy shot. Uses only fixed
/// affine output constraints and a specified independent symmetric
/// physical flip rate. Never uses parameters or the target mean.
/// Corrects a parity sign by the most likely sign of its error given
/// the violated checks. No shot is discarded. Valid only for ideal
/// outputs in the affine space from which the checks were derived.
pub struct ParityRecoveryPlan {
    outputs: usize,
    mask: Vec<u64>,
    checks: Vec<Vec<u64>>,
    fixed: usize,
    negative: Vec<bool>,
    probabilities: Vec<f64>,
    attenuation: f64,
}

impl LinearParityPlan {
    /// Compile a parity of the requested output rows. The same physical
    /// flip model as sampler applies, including shared wires. For h
    /// independent affine checks, max_states bounds 2^h syndrome states.
    /// The temporary probability table uses 16 bytes per state.
    pub fn recovery(
        &self,
        mask: &[u64],
        rate: f64,
        max_states: usize,
    ) -> Result<ParityRecoveryPlan> {
        self.compile_recovery(None, mask, rate, max_states)
    }

    /// Use every fixed parity shared by the two affine output spaces.
    /// Output positions must have corresponding meaning in both plans.
    /// Requires equal output counts and identical physical flip pattern
    /// multiplicities, giving the same symmetric readout channel. The
    /// resulting attenuation applies to either model at any parameters.
    pub fn common_recovery(
        &self,
        other: &Self,
        mask: &[u64],
        rate: f64,
        max_states: usize,
    ) -> Result<ParityRecoveryPlan> {
        if self.outputs != other.outputs || self.plan.flip_patterns() != other.plan.flip_patterns()
        {
            return Err("incompatible recovery outputs or readout channels");
        }
        self.compile_recovery(Some(other), mask, rate, max_states)
    }

    fn compile_recovery(
        &self,
        other: Option<&Self>,
        mask: &[u64],
        rate: f64,
        max_states: usize,
    ) -> Result<ParityRecoveryPlan> {
        if !valid(mask, self.outputs) {
            return Err("invalid output mask");
        }
        if !(0. ..=1.).contains(&rate) {
            return Err("invalid readout flip rate");
        }
        let checks = checks(self, other, max_states)?;
        let fixed = syndrome(&checks, self.offset());
        let states = 1usize << checks.len();
        let mut mass = vec![0.; 2 * states];
        mass[0] = 1.;
        // Joint distribution of syndrome and target error bit. Each
        // independent flip mixes pairs of entries under an involution.
        for (m, k) in self.plan.flip_patterns() {
            let delta = syndrome(&checks, m) * 2 + dot(mask, m);
            if delta == 0 {
                continue;
            }
            let p = rate.min(1. - rate);
            let q = if *k == 1 {
                p
            } else {
                -0.5 * ((-2. * p).ln_1p() * (*k as f64)).exp_m1()
            };
            let q = if rate > 0.5 && k % 2 == 1 { 1. - q } else { q };
            let high = 1usize << delta.ilog2();
            for start in (0..mass.len()).step_by(high * 2) {
                for i in start..start + high {
                    let j = i ^ delta;
                    let (a, b) = (mass[i], mass[j]);
                    mass[i] = (1. - q) * a + q * b;
                    mass[j] = (1. - q) * b + q * a;
                }
            }
        }
        let attenuation = mass
            .as_chunks::<2>()
            .0
            .iter()
            .map(|v| (v[0] - v[1]).abs())
            .sum::<f64>()
            .min(1.);
        let negative = mass
            .as_chunks::<2>()
            .0
            .iter()
            .map(|v| v[1] > v[0])
            .collect();
        // Compact the joint table into its syndrome marginal in place.
        for i in 0..states {
            mass[i] = mass[2 * i] + mass[2 * i + 1];
        }
        mass.truncate(states);
        mass.shrink_to_fit();
        Ok(ParityRecoveryPlan {
            probabilities: mass,
            outputs: self.outputs,
            mask: mask.to_vec(),
            checks,
            fixed,
            negative,
            attenuation,
        })
    }
}

impl ParityRecoveryPlan {
    /// Independent masks with fixed ideal values on the affine support.
    pub fn checks(&self) -> &[Vec<u64>] {
        &self.checks
    }
    /// Expected corrected sign equals this times the ideal mean.
    /// Computed in binary64. Very small values can lose precision.
    pub fn attenuation(&self) -> f64 {
        self.attenuation
    }
    /// Corrected parity bit. False corresponds to signed value +1.
    /// Ties keep the observed bit.
    pub fn corrected(&self, shot: &[u64]) -> Result<bool> {
        Ok(self.diagnose(shot)?.corrected)
    }
    /// Predicted distribution of violated checks for the specified
    /// readout model. Independent of ideal parameters on the assumed
    /// affine support. A mismatch alone cannot identify its cause.
    pub fn syndrome_probabilities(&self) -> &[f64] {
        &self.probabilities
    }

    /// Preserve the uncorrected observation and the check violations.
    pub fn diagnose(&self, shot: &[u64]) -> Result<ParityDiagnostic> {
        if !valid(shot, self.outputs) {
            return Err("invalid output shot");
        }
        let s = syndrome(&self.checks, shot) ^ self.fixed;
        let raw = dot(&self.mask, shot) != 0;
        Ok(ParityDiagnostic {
            raw,
            corrected: raw ^ self.negative[s],
            syndrome: s,
        })
    }
}

/// Classify two ideal branches whose check values differ by a known
/// output flip. Borrows the reference check and readout noise model.
/// Classification uses only the syndrome and equal branch priors.
pub struct BranchReadout<'a> {
    reference: &'a ParityRecoveryPlan,
    delta: usize,
    contrast: f64,
}

impl ParityRecoveryPlan {
    /// Classify reference outputs and outputs shifted by the packed
    /// flip mask. None means the checks cannot separate the branches.
    /// The flip is in requested-output coordinates. This method does
    /// not infer which physical operation caused it. Build time is
    /// linear in the syndrome table, with no new table allocation.
    pub fn branch_readout(&self, flip: &[u64]) -> Result<Option<BranchReadout<'_>>> {
        if !valid(flip, self.outputs) {
            return Err("invalid output flip mask");
        }
        let delta = syndrome(&self.checks, flip);
        if delta == 0 {
            return Ok(None);
        }
        let contrast = 0.5
            * self
                .probabilities
                .iter()
                .enumerate()
                .map(|(s, p)| (p - self.probabilities[s ^ delta]).abs())
                .sum::<f64>();
        Ok(Some(BranchReadout {
            reference: self,
            delta,
            contrast: contrast.min(1.),
        }))
    }
}

impl BranchReadout<'_> {
    /// Total variation between the two modeled syndrome distributions.
    /// The expected signed classification is this times the ideal branch
    /// imbalance. A zero value gives no information under this noise.
    pub fn contrast(&self) -> f64 {
        self.contrast
    }
    /// True selects the shifted branch. Ties are resolved oppositely
    /// for paired syndromes, ensuring a balanced mixture has zero
    /// signed mean even under a different independent additive channel.
    pub fn shifted(&self, shot: &[u64]) -> Result<bool> {
        let p = self.reference;
        if !valid(shot, p.outputs) {
            return Err("invalid output shot");
        }
        let s = syndrome(&p.checks, shot) ^ p.fixed;
        let t = s ^ self.delta;
        Ok(p.probabilities[t] > p.probabilities[s]
            || (p.probabilities[t] == p.probabilities[s] && t < s))
    }
}
