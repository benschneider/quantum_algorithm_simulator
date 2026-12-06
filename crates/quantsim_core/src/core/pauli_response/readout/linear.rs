//! Recover independent contributions to overlapping physical readings.
mod local;
mod phase;
mod recovery;
mod uniform;
use super::super::{frame::SharedFrame, ResponsePlan, LIMIT};
use super::{
    partition::components, BTreeMap, Bits, Frame, Gate, JointParityPlan, ParitySampler,
    ParitySamplingPlan, Result,
};
pub use recovery::{BranchReadout, ParityDiagnostic, ParityRecoveryPlan};

pub(super) struct OutputMap {
    pub offset: Vec<u64>,
    pub basis: Vec<Vec<Vec<u64>>>,
}

/// A joint output represented as the XOR of independent random vectors
/// and a constant offset. Each factor samples a small set of bits. Its
/// basis maps these to the requested output bits, which can be correlated.
/// The map can have a kernel, so several latent outcomes can produce
/// the same physical outcome. No cheap point probability is implied.
pub struct LinearParityPlan {
    plan: ParitySamplingPlan,
    outputs: usize,
    map: OutputMap,
}

// Independent output row signatures restricted to this component.
// Record each row's coordinates, transposed to packed output masks.
fn basis(signatures: &[Bits], active: Bits, m: usize) -> (Vec<usize>, Vec<Vec<u64>>) {
    let mut piv = vec![None; m + 1];
    let mut rows = vec![];
    let mut masks: Vec<Vec<u64>> = vec![];
    for (i, &s) in signatures.iter().enumerate() {
        let mut x = s.and(active);
        let mut coeff = Bits::default();
        while let Some(p) = x.high() {
            if let Some((v, c)) = piv[p] {
                x.xor(v);
                coeff.xor(c);
            } else {
                let k = rows.len();
                rows.push(i);
                masks.push(vec![0; signatures.len().div_ceil(64)]);
                coeff.set(k);
                piv[p] = Some((x, coeff));
                coeff = Bits::unit(k);
                break;
            }
        }
        for j in coeff.ones() {
            masks[j][i / 64] |= 1 << (i % 64);
        }
    }
    (rows, masks)
}

impl LinearParityPlan {
    /// Design for computational parity rows on a zero input. Ok(None)
    /// means a requested row is random under the angle-free Clifford
    /// circuit. Each table uses 2^rank-1 moments for the rank of the
    /// requested signals within its generator component. The usual
    /// joint frame limits apply, including 511 rows and active pulses
    /// combined. max_moments is an aggregate count, not a byte limit.
    pub fn design(
        width: usize,
        params: usize,
        gates: &[Gate],
        parities: &[Vec<usize>],
        max_moments: usize,
    ) -> Result<Option<Self>> {
        let f = Frame::parities(width, params, gates, parities)?;
        Ok(Self::diagonal(f, params, parities.len(), max_moments)?
            .map(|(ideal, map)| Self::assemble(ideal, map, width, parities)))
    }
    fn diagonal(
        f: Frame,
        params: usize,
        n: usize,
        max_moments: usize,
    ) -> Result<Option<(JointParityPlan, OutputMap)>> {
        let m = f.anti.len();
        let mut outputs = Bits::default();
        let mut offset = vec![0; n.div_ceil(64)];
        for i in 0..n {
            outputs.set(i + 1);
            if f.phase(i + 1) & 2 != 0 {
                offset[i / 64] |= 1 << (i % 64);
            }
        }
        if f.flips().iter().any(|v| !v.and(outputs).empty()) {
            return Ok(None);
        }
        let (mut comp, coords) = components(&f, n);
        let mut blocks = BTreeMap::<usize, Bits>::new();
        let mut signatures = vec![Bits::default(); n];
        for i in n + 1..=m {
            blocks.entry(comp.root(i)).or_default().set(i);
            for j in f.anti[i - 1].and(outputs).ones() {
                signatures[j - 1].set(i);
            }
        }
        let mut map = OutputMap {
            offset,
            basis: vec![],
        };
        let mut work = vec![];
        let mut budget = max_moments;
        for active in blocks.into_values() {
            let (rows, masks) = basis(&signatures, active, m);
            if rows.is_empty() {
                continue;
            }
            let size = 1usize.checked_shl(rows.len() as u32).ok_or(LIMIT)?;
            budget = budget
                .checked_sub(size - 1)
                .ok_or("linear parity moment budget exhausted")?;
            map.basis.push(masks);
            work.push((active, rows, size));
        }
        let shared = SharedFrame::new(f, coords, n);
        let mut groups = vec![];
        let mut tables = vec![];
        let mut at = 0;
        for (active, rows, size) in work {
            let mut table = vec![];
            for k in 1..size {
                let mut s = Bits::default();
                for (j, &r) in rows.iter().enumerate() {
                    if k >> j & 1 != 0 {
                        s.set(r + 1);
                    }
                }
                let r =
                    ResponsePlan::from_frame(params, shared.diagonal_component(s, active), true)?;
                table.push((r, 1.));
            }
            tables.push(table);
            groups.push((at..at + rows.len()).collect());
            at += rows.len();
        }
        Ok(Some((JointParityPlan::latent(params, groups, tables), map)))
    }
    fn assemble(
        ideal: JointParityPlan,
        map: OutputMap,
        width: usize,
        parities: &[Vec<usize>],
    ) -> Self {
        Self {
            plan: ParitySamplingPlan::from_ideal(ideal, width, parities),
            map,
            outputs: parities.len(),
        }
    }
    /// Packed constant in the output map. For design this is the
    /// deterministic angle-free output. For with_uniform it is a
    /// representative used together with all latent factors.
    pub fn offset(&self) -> &[u64] {
        &self.map.offset
    }
    /// For each factor, one packed output mask per latent bit. To map
    /// an outcome, XOR its set bits' masks into the offset.
    pub fn basis(&self) -> &[Vec<Vec<u64>>] {
        &self.map.basis
    }
    /// Ideal probabilities of latent outcomes in basis order, first
    /// basis mask least significant. Raw binary64 rounding as in
    /// JointParityPlan::probabilities.
    pub fn probabilities(&self, params: &[f64]) -> Result<Vec<Vec<f64>>> {
        self.plan.ideal().probabilities(params)
    }
    /// Sample the originally requested parities, including optional
    /// independent physical bit flips before parity projection.
    pub fn sampler(&self, params: &[f64], rate: f64, seed: u64) -> Result<ParitySampler> {
        self.plan
            .mapped_sampler(params, rate, seed, Some(&self.map))
    }
}
