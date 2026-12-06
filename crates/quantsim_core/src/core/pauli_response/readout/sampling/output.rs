//! Convolve independent factors in coordinates of their output span.
use super::{lookup::Lookup, xor, Basis, ParitySampler, Result};

/// Fixed-parameter probabilities in a basis of independent packed
/// output masks. Includes physical readout noise and the affine offset.
pub struct ParityOutputTable {
    offset: Vec<u64>,
    basis: Vec<Vec<u64>>,
    pivots: Vec<usize>,
    mass: Vec<f64>,
}

fn bit(v: &[u64], i: usize) -> bool {
    v[i / 64] >> (i % 64) & 1 != 0
}
fn high(v: &[u64]) -> Option<usize> {
    v.iter()
        .rposition(|&x| x != 0)
        .map(|i| 64 * i + v[i].ilog2() as usize)
}

impl ParityOutputTable {
    pub fn offset(&self) -> &[u64] {
        &self.offset
    }
    /// To map an index to an outcome, XOR its set bits' basis
    /// masks into the offset, first basis entry least significant.
    pub fn basis(&self) -> &[Vec<u64>] {
        &self.basis
    }
    pub fn probabilities(&self) -> &[f64] {
        &self.mass
    }
    /// Probability of one packed outcome. Outside the affine span
    /// the probability is zero. Rejects incorrect word counts.
    pub fn probability(&self, shot: &[u64]) -> Result<f64> {
        if shot.len() != self.offset.len() {
            return Err("invalid parity shot width");
        }
        let mut v = self.offset.clone();
        xor(&mut v, shot);
        let k = self.reduce(&mut v);
        Ok(if high(&v).is_none() { self.mass[k] } else { 0. })
    }
    fn reduce(&self, v: &mut [u64]) -> usize {
        let mut k = 0;
        for (i, &j) in self.pivots.iter().enumerate() {
            if bit(v, j) {
                xor(v, &self.basis[i]);
                k |= 1 << i;
            }
        }
        k
    }
    fn coordinate(&mut self, mut v: Vec<u64>, max: usize) -> Option<usize> {
        let k = self.reduce(&mut v);
        if let Some(j) = high(&v) {
            let m = 1 << self.basis.len();
            if m * 2 > max {
                return None;
            }
            self.basis.push(v);
            self.pivots.push(j);
            Some(k | m)
        } else {
            Some(k)
        }
    }
}
struct OutputPlan {
    t: ParityOutputTable,
    groups: Vec<(Vec<usize>, usize)>,
    flips: Vec<(usize, f64, usize)>,
    work: usize,
}
impl ParitySampler {
    fn max_bins(&self, max_bytes: usize) -> usize {
        let small = 9 + 8 * self.words();
        (max_bytes / small).min(256).max(max_bytes / (small + 1))
    }
    pub(super) fn output_cost(&self, bytes: usize, work: usize) -> Option<(usize, usize)> {
        let max = self.max_bins(bytes).min(65536);
        match self.words() {
            0..=1 => return self.rank_cost::<1, 64>(max, work),
            2 => return self.rank_cost::<2, 128>(max, work),
            3..=4 => return self.rank_cost::<4, 256>(max, work),
            5..=8 => return self.rank_cost::<8, 512>(max, work),
            _ => {}
        }
        let p = self.output_plan(max, work)?;
        Some((1 << p.t.basis.len(), p.work))
    }
    fn output_plan(&self, max_states: usize, mut max_work: usize) -> Option<OutputPlan> {
        if max_states == 0 || !self.lookup.is_empty() {
            return None;
        }
        let allowance = max_work;
        let max = max_states.min(65536);
        let mut t = ParityOutputTable {
            offset: self.fixed.clone(),
            basis: vec![],
            pivots: vec![],
            mass: vec![1.],
        };
        // Plan coordinates and check both budgets before convolution.
        let mut groups = vec![];
        for (basis, cdf) in &self.factors {
            let old = 1usize << t.basis.len();
            max_work = max_work.checked_sub(old.checked_mul(cdf.len())?)?;
            let rank = match basis {
                Basis::Rows(v) => v.len(),
                Basis::Masks(v) => v.len(),
            };
            let mut coords = vec![];
            for i in 0..rank {
                let mut x = vec![0; self.words()];
                basis.apply(i, &mut x);
                coords.push(t.coordinate(x, max)?);
            }
            groups.push((coords, 1usize << t.basis.len()));
        }
        let mut flips = vec![];
        for (mask, p) in &self.noise {
            max_work = max_work.checked_sub(2usize << t.basis.len())?;
            let k = t.coordinate(mask.clone(), max)?;
            flips.push((k, *p, 1usize << t.basis.len()));
        }
        Some(OutputPlan {
            t,
            groups,
            flips,
            work: allowance - max_work,
        })
    }
}
impl ParitySampler {
    /// Combine independent draws into a nonnegative distribution
    /// over the span of output and noise masks. No PRNG consumption.
    /// None if a lookup was already prepared or the state/work budget
    /// is exceeded. Up to 65,536 states. Work charges the current
    /// table length per source outcome, including zero bins. Excludes
    /// basis reduction, normalization and allocation overhead.
    pub fn output_table(&self, max_states: usize, max_work: usize) -> Option<ParityOutputTable> {
        let OutputPlan {
            mut t,
            groups,
            flips,
            ..
        } = self.output_plan(max_states, max_work)?;
        let mut next = Vec::new();
        for ((cols, size), (_, cdf)) in groups.into_iter().zip(&self.factors) {
            next.clear();
            next.resize(size, 0.);
            let mut prev = 0.;
            let mut mask = 0;
            for (i, &c) in cdf.iter().enumerate() {
                let p = c - prev;
                prev = c;
                if i > 0 {
                    for &m in &cols[..=i.trailing_zeros() as usize] {
                        mask ^= m
                    }
                }
                if p == 0. {
                    continue;
                }
                for (j, &v) in t.mass.iter().enumerate() {
                    next[j ^ mask] += p * v;
                }
            }
            std::mem::swap(&mut next, &mut t.mass);
        }
        for (k, p, size) in flips {
            if k == 0 {
                continue;
            }
            t.mass.resize(size, 0.);
            let high = 1usize << k.ilog2();
            for start in (0..size).step_by(2 * high) {
                for i in start..start + high {
                    let j = i ^ k;
                    let (a, b) = (t.mass[i], t.mass[j]);
                    t.mass[i] = a * (1. - p) + b * p;
                    t.mass[j] = b * (1. - p) + a * p;
                }
            }
        }
        let sum = t.mass.iter().sum::<f64>();
        for p in &mut t.mass {
            *p /= sum;
        }
        Some(t)
    }

    /// Try one alias table for the combined output distribution.
    /// Falls back to with_lookup(max_bytes) if the rank or convolution
    /// work exceeds the allowance. max_bytes bounds retained lookup
    /// payload, excluding headers and construction scratch. Uses one
    /// random word per combined draw with 48–53 independent coin bits.
    /// Call before with_lookup. Successful combination changes the
    /// seeded draw sequence and preserves probabilities to numerical
    /// and PRNG precision. No automatic shot-count heuristic.
    pub fn with_output_lookup(self, max_bytes: usize, max_work: usize) -> Self {
        self.with_sampling_lookup(max_bytes, max_work, 8)
    }

    /// Try a combined output lookup within the supplied work allowance,
    /// then group remaining source factors into alias tables of at most
    /// 2^min(group_bits,8) entries. Zero work skips combination. Zero
    /// group bits disables the grouped fallback. Byte and work limits
    /// have the same meaning as in with_output_lookup. Call on a fresh
    /// sampler. Different preparations can give different seeded draws.
    pub fn with_sampling_lookup(
        mut self,
        max_bytes: usize,
        max_work: usize,
        group_bits: u8,
    ) -> Self {
        if max_work == 0 {
            return self.grouped_lookup(max_bytes, group_bits);
        }
        let states = self.max_bins(max_bytes);
        if self.factors.is_empty() && self.noise.is_empty() {
            return self;
        }
        if let Some(t) = self.output_table(states, max_work) {
            self.lookup
                .push(Lookup::new(t.mass, &t.basis, self.words()));
            self.factors.clear();
            self.noise.clear();
            self
        } else {
            self.grouped_lookup(max_bytes, group_bits)
        }
    }
}
