//! Bounded product distributions with packed XOR outputs.
use super::{xor, ParitySampler};

pub(super) struct Lookup {
    // Low bits select the bucket. Disjoint high bits supply the coin.
    cut: Vec<u64>,
    alias: Vec<u8>,
    wide: Vec<u16>,
    shift: u32,
    masks: Vec<u64>,
}

impl Lookup {
    pub(super) fn new(mut p: Vec<f64>, basis: &[Vec<u64>], words: usize) -> Self {
        let n = p.len();
        debug_assert!(n.is_power_of_two() && n <= 65536);
        let shift = 11.max(n.trailing_zeros());
        let scale = 1u64 << (64 - shift);
        let total = p.iter().sum::<f64>();
        let mut low = vec![];
        let mut high = vec![];
        for (i, v) in p.iter_mut().enumerate() {
            *v *= n as f64 / total;
            if *v < 1. {
                low.push(i)
            } else {
                high.push(i)
            }
        }
        let mut cut = vec![scale; n];
        let mut alias = vec![0; if n <= 256 { n } else { 0 }];
        let mut wide = vec![0; if n > 256 { n } else { 0 }];
        while !low.is_empty() && !high.is_empty() {
            let a = low.pop().unwrap();
            let b = high.pop().unwrap();
            cut[a] = (p[a] * scale as f64).round() as u64;
            if n <= 256 {
                alias[a] = b as u8;
            } else {
                wide[a] = b as u16;
            }
            p[b] -= 1. - p[a];
            if p[b] < 1. {
                low.push(b);
            } else {
                high.push(b);
            }
        }
        let mut masks = vec![0; n * words];
        for i in 1..n {
            let base = (i & (i - 1)) * words;
            let mask = &basis[i.trailing_zeros() as usize];
            for w in 0..words {
                masks[i * words + w] = masks[base + w] ^ mask[w];
            }
        }
        Self {
            cut,
            alias,
            wide,
            shift,
            masks,
        }
    }
    fn alias_at(&self, k: usize) -> usize {
        if self.wide.is_empty() {
            self.alias[k] as usize
        } else {
            self.wide[k] as usize
        }
    }
    pub(super) fn apply(&self, x: u64, out: &mut [u64]) {
        let k = x as usize & (self.cut.len() - 1);
        let i = if x >> self.shift < self.cut[k] {
            k
        } else {
            self.alias_at(k)
        };
        let w = out.len();
        xor(out, &self.masks[i * w..(i + 1) * w]);
    }
}

impl ParitySampler {
    /// Combine independent draws into lookup tables of at most 256
    /// outcomes each, subject to the given additional payload budget.
    /// Remaining draws use the scalar sampler. Excludes allocation
    /// headers and temporary storage. Changes the seeded draw sequence,
    /// preserving the distribution up to floating-point/PRNG precision.
    /// Call once before drawing when preparing many shots.
    pub fn with_lookup(self, max_bytes: usize) -> Self {
        self.grouped_lookup(max_bytes, 8)
    }
    pub(super) fn grouped_lookup(mut self, max_bytes: usize, bits: u8) -> Self {
        if bits == 0 {
            return self;
        }
        let words = self.words();
        let entry = 9 + 8 * words;
        let mut budget = max_bytes.saturating_sub(self.lookup_bytes());
        let mut factors = std::mem::take(&mut self.factors).into_iter().peekable();
        let mut noise = std::mem::take(&mut self.noise).into_iter().peekable();
        while budget >= 2 * entry {
            let cap = (budget / entry).min(1usize << bits.min(8));
            let mut p = vec![1.];
            let mut basis = vec![];
            while let Some((_, v)) = factors.peek() {
                if v.len() > cap {
                    self.factors.push(factors.next().unwrap());
                    continue;
                }
                if v.len() > cap / p.len() {
                    break;
                }
                let (group, cdf) = factors.next().unwrap();
                let mut next = Vec::with_capacity(cdf.len() * p.len());
                let mut prev = 0.;
                for c in cdf {
                    next.extend(p.iter().map(|v| v * (c - prev)));
                    prev = c;
                }
                basis.extend(group.masks(words));
                p = next;
            }
            while p.len() * 2 <= cap {
                let Some((mask, q)) = noise.next() else {
                    break;
                };
                for i in 0..p.len() {
                    p.push(p[i] * q);
                    p[i] *= 1. - q;
                }
                basis.push(mask);
            }
            if basis.is_empty() {
                break;
            }
            budget -= entry * p.len();
            self.lookup.push(Lookup::new(p, &basis, words));
        }
        self.factors.extend(factors);
        self.noise.extend(noise);
        self
    }
    /// Payload bytes used by the optional lookup tables.
    pub fn lookup_bytes(&self) -> usize {
        self.lookup
            .iter()
            .map(|t| 9 * t.cut.len() + t.wide.len() + 8 * t.masks.len())
            .sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn alias_distribution_matches_input_and_skips_zero_bins() {
        for n in [2usize, 4, 16, 256, 512, 4096, 65536] {
            let basis: Vec<_> = (0..n.trailing_zeros()).map(|i| vec![1 << i]).collect();
            let p: Vec<_> = (0..n).map(|i| ((i * 79) % 13) as f64).collect();
            let t = Lookup::new(p.clone(), &basis, 1);
            let mut mass = vec![0.; n];
            for i in 0..n {
                assert_eq!(t.masks[i], i as u64);
                let a = t.cut[i] as f64 / (1u64 << (64 - t.shift)) as f64;
                mass[i] += a / n as f64;
                mass[t.alias_at(i)] += (1. - a) / n as f64;
            }
            let sum = p.iter().sum::<f64>();
            for (a, b) in mass.into_iter().zip(p) {
                assert!((a - b / sum).abs() < 1e-14);
                if b == 0. {
                    assert_eq!(a, 0.);
                }
            }
        }
    }
}
