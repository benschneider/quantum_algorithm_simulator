//! Sample independent ideal parity factors and XOR shared readout errors.
mod cost;
pub use cost::ParityLookupCost;
mod event;
mod lookup;
mod output;
use super::{BTreeMap, Gate, JointParityPlan, Result};
pub use event::{ConditionalParitySampler, FactorPrecision, ParityEvent};
pub use output::ParityOutputTable;
use rand::{rngs::StdRng, Rng, SeedableRng};

/// Reusable ideal joint plan and a classical map of independent physical
/// readout flips. Overlapping noisy parities need no merged quantum table.
pub struct ParitySamplingPlan {
    ideal: JointParityPlan,
    words: usize,
    patterns: Vec<(Vec<u64>, usize)>,
}

impl ParitySamplingPlan {
    /// Compile with the same ideal moment budget as JointParityPlan.
    /// The additional map has at most width distinct masks, each packed
    /// into ceil(parities.len()/64) words.
    pub fn new(
        width: usize,
        params: usize,
        gates: &[Gate],
        parities: &[Vec<usize>],
        max_moments: usize,
    ) -> Result<Self> {
        let ideal = JointParityPlan::new(width, params, gates, parities, 0., max_moments)?;
        Ok(Self::from_ideal(ideal, width, parities))
    }

    pub(super) fn from_ideal(
        ideal: JointParityPlan,
        width: usize,
        parities: &[Vec<usize>],
    ) -> Self {
        let words = parities.len().div_ceil(64);
        let mut columns = vec![0u64; words * width];
        for (j, row) in parities.iter().enumerate() {
            for &w in row {
                columns[w * words + j / 64] |= 1 << (j % 64);
            }
        }
        let mut patterns = BTreeMap::new();
        if words != 0 {
            for col in columns.chunks_exact(words) {
                if col.iter().any(|&x| x != 0) {
                    *patterns.entry(col).or_insert(0) += 1;
                }
            }
        }
        let patterns = patterns.into_iter().map(|(x, m)| (x.to_vec(), m)).collect();
        Self {
            ideal,
            words,
            patterns,
        }
    }

    pub fn ideal(&self) -> &JointParityPlan {
        &self.ideal
    }
    /// Each pair contains the packed mask of output parity indices
    /// toggled together and its multiplicity among physical wires.
    pub fn flip_patterns(&self) -> &[(Vec<u64>, usize)] {
        &self.patterns
    }

    /// Prepare a seeded stream for fixed parameters and a common
    /// independent physical flip probability. The distribution is exact
    /// up to floating-point and PRNG resolution. This stream has its own
    /// draw order and does not reproduce seeds of other backends.
    pub fn sampler(&self, params: &[f64], rate: f64, seed: u64) -> Result<ParitySampler> {
        self.mapped_sampler(params, rate, seed, None)
    }

    pub(super) fn mapped_sampler(
        &self,
        params: &[f64],
        rate: f64,
        seed: u64,
        map: Option<&super::linear::OutputMap>,
    ) -> Result<ParitySampler> {
        if !(0. ..=1.).contains(&rate) {
            return Err("invalid readout flip rate");
        }
        let tables = self.ideal.probabilities(params)?;
        let mut factors = Vec::new();
        for (group, mut table) in self.ideal.partition().groups().iter().zip(tables) {
            // Reject substantive negative mass or normalization error.
            let mut mass = 0.;
            let mut negative = 0.;
            for p in &mut table {
                if !p.is_finite() {
                    return Err("invalid parity probability");
                }
                negative += (-*p).max(0.);
                mass += p.max(0.);
                *p = mass;
            }
            if negative > 1e-10 || (mass - 1.).abs() > 1e-10 {
                return Err("invalid parity distribution");
            }
            for p in &mut table {
                *p /= mass;
            }
            let basis = match map {
                None => Basis::Rows(group.clone()),
                Some(m) => Basis::Masks(m.basis[factors.len()].clone()),
            };
            factors.push((basis, table));
        }
        let mut fixed = vec![0u64; self.words];
        if let Some(m) = map {
            fixed.copy_from_slice(&m.offset);
        }
        let mut noise = vec![];
        let p = rate.min(1. - rate);
        for (mask, count) in &self.patterns {
            if rate > 0.5 && count % 2 == 1 {
                xor(&mut fixed, mask);
            }
            if p > 0. {
                let q = if *count == 1 {
                    p
                } else {
                    -0.5 * ((-2. * p).ln_1p() * (*count as f64)).exp_m1()
                };
                noise.push((mask.clone(), q));
            }
        }
        Ok(ParitySampler {
            factors,
            fixed,
            noise,
            lookup: Vec::new(),
            rng: StdRng::seed_from_u64(seed),
        })
    }
}

fn xor(a: &mut [u64], b: &[u64]) {
    for (x, y) in a.iter_mut().zip(b) {
        *x ^= *y;
    }
}

enum Basis {
    Rows(Vec<usize>),
    Masks(Vec<Vec<u64>>),
}
impl Basis {
    fn apply(&self, k: usize, out: &mut [u64]) {
        match self {
            Self::Rows(r) => {
                let w = r[k];
                out[w / 64] ^= 1 << (w % 64);
            }
            Self::Masks(m) => xor(out, &m[k]),
        }
    }
    fn masks(self, words: usize) -> Vec<Vec<u64>> {
        match self {
            Self::Rows(r) => r
                .into_iter()
                .map(|w| {
                    let mut m = vec![0; words];
                    m[w / 64] = 1 << (w % 64);
                    m
                })
                .collect(),
            Self::Masks(m) => m,
        }
    }
}

/// A streaming sampler. Each draw overwrites a caller-owned packed buffer.
pub struct ParitySampler {
    factors: Vec<(Basis, Vec<f64>)>,
    fixed: Vec<u64>,
    noise: Vec<(Vec<u64>, f64)>,
    lookup: Vec<lookup::Lookup>,
    rng: StdRng,
}
impl ParitySampler {
    /// Required number of words in the draw buffer.
    pub fn words(&self) -> usize {
        self.fixed.len()
    }
    /// Bit i of word k is parity 64*k+i in the original row order.
    /// A wrong-length buffer leaves the RNG and buffer unchanged.
    pub fn draw(&mut self, out: &mut [u64]) -> Result<()> {
        if out.len() != self.words() {
            return Err("invalid parity shot width");
        }
        out.copy_from_slice(&self.fixed);
        for t in &self.lookup {
            t.apply(self.rng.gen(), out);
        }
        for (group, cdf) in &self.factors {
            let u = self.rng.gen::<f64>();
            let mut k = cdf.partition_point(|&c| c <= u);
            while k != 0 {
                group.apply(k.trailing_zeros() as usize, out);
                k &= k - 1;
            }
        }
        for (mask, p) in &self.noise {
            if self.rng.gen::<f64>() < *p {
                xor(out, mask);
            }
        }
        Ok(())
    }
}
