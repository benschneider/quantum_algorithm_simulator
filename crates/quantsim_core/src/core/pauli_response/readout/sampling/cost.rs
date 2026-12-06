//! Structural costs for candidate sampling preparations.
use super::ParitySampler;

/// Counts for preparing a fresh sampler with with_sampling_lookup.
/// These describe operations and retained payload, not measured times.
#[derive(Debug, Clone, Copy, Default)]
pub struct ParityLookupCost {
    pub group_bits: u8,
    /// Zero for grouped or direct sampling, otherwise the exact work
    /// allowance needed for the combined table.
    pub convolution_work: usize,
    pub packed_sources: usize,
    pub alias_bins: usize,
    pub alias_tables: usize,
    pub payload_bytes: usize,
    pub scalar_factors: usize,
    /// Sum of latent widths over remaining scalar factors.
    pub scalar_bits: usize,
    pub scalar_flips: usize,
}
impl ParitySampler {
    /// Enumerate direct, 3-, 5- and 8-bit grouped, and feasible combined
    /// preparations. No random numbers or probability tables are generated.
    /// Requires a fresh sampler. A combined option counts output_table's
    /// prefix ranks, with fixed scratch through 512 output bits.
    /// Pass a row's convolution_work and group_bits to with_sampling_lookup
    /// with the same byte limit. No hardware-specific timing policy.
    pub fn lookup_costs(&self, max_bytes: usize, max_work: usize) -> Option<Vec<ParityLookupCost>> {
        if !self.lookup.is_empty() {
            return None;
        }
        let direct = ParityLookupCost {
            scalar_factors: self.factors.len(),
            scalar_bits: self
                .factors
                .iter()
                .map(|(_, v)| v.len().ilog2() as usize)
                .sum(),
            scalar_flips: self.noise.len(),
            ..Default::default()
        };
        let entry = 9 + 8 * self.words();
        let mut options = vec![direct];
        for bits in [3, 5, 8] {
            let mut row = ParityLookupCost {
                group_bits: bits,
                ..direct
            };
            let mut it = self.factors.iter().map(|(_, v)| v.len()).peekable();
            let mut budget = max_bytes;
            while budget >= 2 * entry {
                let cap = (budget / entry).min(1 << bits);
                let mut bins = 1;
                while let Some(&n) = it.peek() {
                    if n > cap {
                        it.next();
                        continue;
                    }
                    if n > cap / bins {
                        break;
                    }
                    it.next();
                    bins *= n;
                    row.packed_sources += 1;
                    row.scalar_factors -= 1;
                    row.scalar_bits -= n.ilog2() as usize;
                }
                while row.scalar_flips > 0 && bins * 2 <= cap {
                    bins *= 2;
                    row.scalar_flips -= 1;
                    row.packed_sources += 1;
                }
                if bins == 1 {
                    break;
                }
                row.alias_bins += bins;
                row.alias_tables += 1;
                budget -= bins * entry;
            }
            row.payload_bytes = max_bytes - budget;
            options.push(row);
        }
        if direct.scalar_factors + direct.scalar_flips > 0 && max_work > 0 {
            if let Some((bins, work)) = self.output_cost(max_bytes, max_work) {
                options.push(ParityLookupCost {
                    convolution_work: work,
                    packed_sources: direct.scalar_factors + direct.scalar_flips,
                    alias_bins: bins,
                    alias_tables: 1,
                    payload_bytes: bins * (entry + usize::from(bins > 256)),
                    ..Default::default()
                });
            }
        }
        Some(options)
    }
}

// At most 16 independent masks fit the combined lookup. Only the
// rank of each prefix matters for its cost. Coordinates are unnecessary.
struct Span<const W: usize, const P: usize> {
    slots: [u8; P],
    rows: [[u64; W]; 16],
    rank: usize,
    limit: usize,
}
impl<const W: usize, const P: usize> Span<W, P> {
    fn insert(&mut self, mut x: [u64; W]) -> Option<()> {
        for j in (0..W).rev() {
            while x[j] != 0 {
                let k = j * 64 + x[j].ilog2() as usize;
                let slot = self.slots[k];
                if slot == 0 {
                    if self.rank == self.limit {
                        return None;
                    }
                    self.rows[self.rank] = x;
                    self.rank += 1;
                    self.slots[k] = self.rank as u8;
                    return Some(());
                }
                for (v, y) in x.iter_mut().zip(&self.rows[(slot - 1) as usize]) {
                    *v ^= y;
                }
            }
        }
        Some(())
    }
}
impl ParitySampler {
    pub(super) fn rank_cost<const W: usize, const P: usize>(
        &self,
        max: usize,
        work: usize,
    ) -> Option<(usize, usize)> {
        if max == 0 {
            return None;
        }
        let mut span = Span::<W, P> {
            slots: [0; P],
            rows: [[0; W]; 16],
            rank: 0,
            limit: max.ilog2() as usize,
        };
        let mut left = work;
        for (b, cdf) in &self.factors {
            left = left.checked_sub(cdf.len().checked_mul(1 << span.rank)?)?;
            for i in 0..cdf.len().ilog2() as usize {
                let mut x = [0; W];
                b.apply(i, &mut x);
                span.insert(x)?;
            }
        }
        for (mask, _) in &self.noise {
            left = left.checked_sub(2 << span.rank)?;
            let mut x = [0; W];
            x[..mask.len()].copy_from_slice(mask);
            span.insert(x)?;
        }
        Some((1 << span.rank, work - left))
    }
}
