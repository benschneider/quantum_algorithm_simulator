use super::super::super::index::rows::{native_pool, reduce_echelon, transpose_tile};
use super::{parity, PackedTranslations, QuadraticIndex, SupportConstraint};
use rayon::prelude::*;
use std::sync::{
    atomic::{AtomicU64, Ordering::Relaxed},
    Arc, RwLock, RwLockReadGuard,
};
use std::time::{Duration, Instant};

#[derive(Debug, Clone)]
pub(super) struct BlockedRows {
    rows: Vec<u64>,
    // Raw row phases are needed when backward reduction eventually runs.
    phases: Vec<u8>,
    budget_ns: u64,
    solve_ns: Arc<AtomicU64>,
}

impl BlockedRows {
    pub(super) fn time_solve<T>(&self, solve: impl FnOnce() -> T) -> T {
        let start = Instant::now();
        let result = solve();
        self.solve_ns
            .fetch_add(start.elapsed().as_nanos() as u64, Relaxed);
        result
    }
}

const PANEL_BITS: usize = 8;
const TABLE_ROWS: usize = 1 << PANEL_BITS;
const TILE: usize = 4;

impl PackedTranslations {
    pub(in super::super::super) fn with_blocked_phase(mut self, budget: Duration) -> Self {
        let words = self.reference.len();
        let rank = self.rank();
        let mut constraints: Vec<_> = self
            .by_pivot
            .iter()
            .enumerate()
            .filter(|(_, row)| row.is_none())
            .map(|(wire, _)| SupportConstraint {
                wire,
                pivots: vec![0; words],
            })
            .collect();
        // Recover only the reduced free columns for support and seeded sampling.
        for (pivot, row) in self.by_pivot.iter().enumerate() {
            let Some(row) = row else { continue };
            let x = &self.data[2 * row * words..(2 * row + 1) * words];
            for c in &mut constraints {
                let direct = (x[c.wire / 64] >> (c.wire % 64)) as u8 & 1;
                if direct ^ parity(x, &c.pivots) != 0 {
                    c.pivots[pivot / 64] |= 1 << (pivot % 64);
                }
            }
        }
        let pivots: Vec<_> = self
            .by_pivot
            .iter()
            .enumerate()
            .rev()
            .filter_map(|(p, r)| r.map(|_| p))
            .collect();
        let raw_phases = self.phases.clone();
        let mut echelon = Vec::with_capacity(rank * words);
        for (r, row) in self.data.chunks_exact(2 * words).enumerate() {
            echelon.extend_from_slice(&row[..words]);
            self.phases[r] = (self.phases[r] + 2 * parity(&row[words..], &self.reference)) & 3;
        }
        // For commuting rows Z_low.X_high = X_low.Z_high. The latter dot
        // ends at the low pivot. Tile the high pivots, packing 64 answers per word.
        let work = |tile: usize| {
            let first = tile * TILE;
            let end = (first + TILE).min(words);
            let start_row = pivots.partition_point(|p| p / 64 >= end);
            let mut products = vec![[0u64; TILE]; rank - start_row];
            let mut table = [[0u64; TILE]; TABLE_ROWS];
            for input in 0..end {
                let mut cols = [[0u64; 64]; TILE];
                for (j, col) in cols[..end - first].iter_mut().enumerate() {
                    for (bit, v) in col.iter_mut().enumerate() {
                        if let Some(Some(row)) = self.by_pivot.get(64 * (first + j) + bit) {
                            *v = self.data[(2 * row + 1) * words + input];
                        }
                    }
                    transpose_tile(col);
                }
                let stop = pivots.partition_point(|p| p / 64 >= input);
                for shift in (0..64).step_by(PANEL_BITS) {
                    for bit in 0..PANEL_BITS {
                        for i in 0..1usize << bit {
                            for j in 0..TILE {
                                table[(1 << bit) + i][j] = table[i][j] ^ cols[j][shift + bit];
                            }
                        }
                    }
                    for (r, prod) in products[..stop - start_row].iter_mut().enumerate() {
                        let code =
                            ((echelon[(r + start_row) * words + input] >> shift) & 255) as usize;
                        for j in 0..TILE {
                            prod[j] ^= table[code][j];
                        }
                    }
                }
            }
            (first, start_row, products)
        };
        let tiles = words.div_ceil(TILE);
        let results: Vec<_> = if let Some(pool) = native_pool() {
            pool.install(|| (0..tiles).into_par_iter().map(work).collect())
        } else {
            (0..tiles).map(work).collect()
        };
        let mut size = 0;
        let row_offsets: Vec<_> = pivots
            .iter()
            .map(|p| {
                let start = size;
                size += words - p / 64;
                start
            })
            .collect();
        let mut pairs = vec![0; size];
        for (first, start, products) in results {
            for (r, prod) in (start..rank).zip(products) {
                let pivot = pivots[r];
                for w in first.max(pivot / 64)..(first + TILE).min(words) {
                    let mut bits = prod[w - first];
                    if w == pivot / 64 {
                        bits &= !(u64::MAX >> (63 - pivot % 64));
                    }
                    pairs[row_offsets[r] + w - pivot / 64] = bits;
                }
            }
        }
        let rows = std::mem::replace(&mut self.data, pairs);
        self.quadratic = Some(QuadraticIndex {
            constraints,
            row_offsets,
            blocked: Some(BlockedRows {
                rows,
                phases: raw_phases,
                budget_ns: budget.as_nanos() as u64,
                solve_ns: Arc::new(AtomicU64::new(0)),
            }),
        });
        // The outer handle keeps only immutable metadata for marginal
        // queries. Clones share one read-mostly index and a single conversion.
        let mut handle = Self {
            reference: Vec::new(),
            data: Vec::new(),
            by_pivot: Vec::new(),
            phases: Vec::new(),
            varied: self.varied.clone(),
            quadratic: None,
            adaptive: None,
        };
        handle.adaptive = Some(Arc::new(RwLock::new(self)));
        handle
    }

    pub(in super::super::super) fn adaptive_rows(&self) -> Option<RwLockReadGuard<'_, Self>> {
        let index = self.adaptive.as_ref()?;
        let read = index.read().unwrap();
        let blocked = read.quadratic.as_ref().and_then(|q| q.blocked.as_ref());
        if !blocked.is_some_and(|b| b.solve_ns.load(Relaxed) >= b.budget_ns) {
            return Some(read);
        }
        drop(read);
        let mut write = index.write().unwrap();
        if let Some(blocked) = write.quadratic.as_mut().and_then(|q| q.blocked.take()) {
            let pivots: Vec<_> = write
                .by_pivot
                .iter()
                .enumerate()
                .rev()
                .filter_map(|(pivot, row)| row.map(|_| pivot))
                .collect();
            // Release the blocked pair matrix before forming the reduced one.
            write.data = Vec::new();
            (write.data, write.phases) =
                reduce_echelon(write.reference.len(), blocked.rows, blocked.phases, &pivots);
            write.compact_quadratic_phase();
        }
        drop(write);
        Some(index.read().unwrap())
    }

    pub(super) fn scalar_coordinates(&self, residual: &mut [u64], q: &BlockedRows) -> Vec<u64> {
        let words = residual.len();
        let mut selected = vec![0; words];
        for w in (0..words).rev() {
            while residual[w] != 0 {
                let bit = 63 - residual[w].leading_zeros() as usize;
                let mask = 1u64 << bit;
                if let Some(row) = self.by_pivot[64 * w + bit] {
                    selected[w] |= mask;
                    for (v, x) in residual[..=w].iter_mut().zip(&q.rows[2 * row * words..]) {
                        *v ^= x;
                    }
                } else {
                    residual[w] ^= mask;
                }
            }
        }
        selected
    }
    pub(super) fn solve_coordinates(
        &self,
        residuals: &mut [u64],
        quadratic: &BlockedRows,
    ) -> Vec<u64> {
        let words = self.reference.len();
        let mut selected = vec![0; residuals.len()];
        let mut table = vec![0; TABLE_ROWS * words];
        for word in (0..words).rev() {
            let prefix = word + 1;
            for shift in (0..64).step_by(PANEL_BITS).rev() {
                let first = word * 64 + shift;
                if first >= self.by_pivot.len() {
                    continue;
                }
                let end = (first + PANEL_BITS).min(self.by_pivot.len());
                let mut mask = 0;
                let mut patterns = [0u8; TABLE_ROWS];
                let mut choices = [0u8; TABLE_ROWS];
                let mut by_pattern = [0usize; TABLE_ROWS];
                let mut count = 1;
                for (bit, row) in self.by_pivot[first..end].iter().enumerate() {
                    let Some(row) = row else { continue };
                    mask |= 1 << bit;
                    let start = 2 * row * words;
                    let x = &quadratic.rows[start..start + prefix];
                    let (previous, added) = table.split_at_mut(count * prefix);
                    let pivot_pattern = (x[word] >> shift) as u8;
                    for (i, (src, dst)) in previous
                        .chunks_exact(prefix)
                        .zip(added.chunks_exact_mut(prefix))
                        .enumerate()
                    {
                        for ((dst, src), x) in dst.iter_mut().zip(src).zip(x) {
                            *dst = src ^ x;
                        }
                        patterns[count + i] = patterns[i] ^ pivot_pattern;
                        choices[count + i] = choices[i] | (1 << bit);
                    }
                    count *= 2;
                }
                for (index, &pattern) in patterns[..count].iter().enumerate() {
                    by_pattern[usize::from(pattern & mask)] = index;
                }
                for (residual, selected) in residuals
                    .chunks_exact_mut(words)
                    .zip(selected.chunks_exact_mut(words))
                {
                    let code = (residual[word] >> shift) as u8 & mask;
                    if code != 0 {
                        let index = by_pattern[usize::from(code)];
                        for (bits, update) in residual[..prefix]
                            .iter_mut()
                            .zip(&table[index * prefix..(index + 1) * prefix])
                        {
                            *bits ^= update;
                        }
                        selected[word] |= u64::from(choices[index]) << shift;
                    }
                }
            }
        }
        selected
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::BasisIndex;

    #[test]
    fn shared_conversion_preserves_phases_support_and_sampling_masks() {
        // Echelon generators are products of Y on these subsets. Every row
        // has even weight, so the affine support through |1> has odd parity.
        let pivots: Vec<_> = (1..8).rev().collect();
        let mut data = Vec::new();
        let mut phases = Vec::new();
        for &p in &pivots {
            let mut mask = (1u64 << p) | ((1u64 << p) - 1) / 3;
            // Choose the free (bit zero) column for even parity.
            mask &= !1;
            mask |= u64::from(mask.count_ones() % 2 != 0);
            data.extend([mask, mask]);
            phases.push((mask.count_ones() % 4) as u8);
        }
        let original = PackedTranslations::new(8, vec![1], data, phases);
        let blocked = original
            .clone()
            .with_blocked_phase(Duration::from_secs(3600));
        let addresses: Vec<_> = (0..256u32).rev().map(BasisIndex::from).collect();
        let expected: Vec<_> = addresses.iter().map(|q| original.phase(q)).collect();
        let expected_masks: Vec<_> = pivots
            .iter()
            .map(|&p| BasisIndex::from((1u64 << p) | 1))
            .collect();
        assert_eq!(blocked.rank(), pivots.len());
        assert_eq!(blocked.x_masks(), expected_masks);
        assert_eq!(blocked.phase(&BasisIndex::from(0u8)), None);
        let shared = blocked.adaptive.as_ref().unwrap();
        let spent = {
            let lock = shared.read().unwrap();
            lock.quadratic
                .as_ref()
                .unwrap()
                .blocked
                .as_ref()
                .unwrap()
                .solve_ns
                .clone()
        };
        assert_eq!(spent.load(Relaxed), 0);
        assert_eq!(blocked.quadratic_batch(&addresses, 8).unwrap(), expected);
        assert!(spent.load(Relaxed) > 0);
        // Make the next read repay its budget without relying on a clock
        // duration or scheduler interleaving to trigger the switch.
        shared
            .write()
            .unwrap()
            .quadratic
            .as_mut()
            .unwrap()
            .blocked
            .as_mut()
            .unwrap()
            .budget_ns = 0;
        std::thread::scope(|scope| {
            for _ in 0..4 {
                let handle = blocked.clone();
                let addresses = &addresses;
                let expected = &expected;
                scope.spawn(move || {
                    assert_eq!(&handle.quadratic_batch(addresses, 8).unwrap(), expected);
                });
            }
        });
        assert!(shared
            .read()
            .unwrap()
            .quadratic
            .as_ref()
            .unwrap()
            .blocked
            .is_none());
        assert_eq!(
            addresses
                .iter()
                .map(|q| blocked.phase(q))
                .collect::<Vec<_>>(),
            expected
        );
        assert_eq!(blocked.x_masks(), expected_masks);
    }
}
