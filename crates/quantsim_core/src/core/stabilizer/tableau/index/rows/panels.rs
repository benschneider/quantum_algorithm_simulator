//! Group dense X pivots so a target row is multiplied once per panel.

use super::{multiply_row, PackedRows};

const PANEL_BITS: usize = 6;
const COMBINATIONS: usize = 1 << PANEL_BITS;
const SUBSET_MASK: u8 = (COMBINATIONS - 1) as u8;
const PAIRED_WORDS: usize = 32;
const MIN_ROWS: usize = 128;
const WIDE_PANEL_BITS: usize = 8;
const WIDE_PANEL_ROWS: usize = 512;

// A single eight-pivot table has 256 entries versus 64 for six pivots.
// Amortize the extra products over a large target set, then switch back
// as elimination advances. The paired 32-word kernel has its own layout.
fn panel_bits(remaining: usize, paired: bool) -> usize {
    if paired {
        2 * PANEL_BITS
    } else if remaining >= WIDE_PANEL_ROWS {
        WIDE_PANEL_BITS
    } else {
        PANEL_BITS
    }
}

pub(super) fn reduce(rows: &mut PackedRows, wires: usize) -> usize {
    let mut workspace = Panel::new(rows);
    let mut second = (rows.words == PAIRED_WORDS).then(|| Panel::new(rows));
    let mut end = wires;
    let mut rank = 0;
    while end != 0 && rows.phases.len() - rank >= MIN_ROWS {
        // Keep each panel inside a single packed X word.
        let start = (end - 1) / 64 * 64;
        let start =
            start.max(end.saturating_sub(panel_bits(rows.phases.len() - rank, second.is_some())));
        rank = workspace.reduce(rows, start, end, rank, second.as_mut());
        end = start;
    }
    rows.reduce(rank, 0, (0..end).rev())
}

#[cfg(feature = "quadratic-stabilizer-index")]
pub(super) fn reduce_above(rows: &mut PackedRows, pivots: &[usize]) {
    if pivots.is_empty() {
        return;
    }
    let words = rows.words;
    let row_words = words * 2;
    let mut panel = Panel::new(rows);
    let mut second = (words == PAIRED_WORDS).then(|| Panel::new(rows));
    let mut active_x_words = Vec::new();
    let mut end = pivots.len();
    while end != 0 {
        let low = pivots[end - 1];
        let word = low / 64;
        let shift = low % 64;
        let limit = (low + panel_bits(end, second.is_some())).min((word + 1) * 64);
        let mut first = end - 1;
        while first > 0 && pivots[first - 1] < limit {
            first -= 1;
        }

        // Clear the pivot bits inside the panel from low to high. Higher
        // pivot rows retain their own pivot throughout these operations.
        let (targets, pivots_and_tail) = rows.data.split_at_mut(first * row_words);
        let (target_phases, pivot_phases) = rows.phases.split_at_mut(first);
        let panel_rows = &mut pivots_and_tail[..(end - first) * row_words];
        let panel_phases = &mut pivot_phases[..end - first];
        let mut mask = 0;
        for i in (0..end - first).rev() {
            let bit = 1 << (pivots[first + i] % 64);
            mask |= (bit >> shift) as u16;
            let (higher, lower) = panel_rows.split_at_mut(i * row_words);
            let (higher_phases, lower_phases) = panel_phases.split_at_mut(i);
            let pivot = &lower[..row_words];
            for (target, phase) in higher.chunks_exact_mut(row_words).zip(higher_phases) {
                if target[word] & bit != 0 {
                    multiply_row(target, phase, pivot, lower_phases[0], words);
                }
            }
        }

        if let Some(second) = second
            .as_mut()
            .filter(|_| first != 0 && pivots[first] >= low + PANEL_BITS)
        {
            let high_count = pivots[first..end].partition_point(|&pivot| pivot >= low + PANEL_BITS);
            panel.apply_pair(
                second,
                (panel_rows, panel_phases),
                (targets, target_phases),
                |row| (row[word] >> shift) as u16,
                mask,
                high_count,
            );
        } else if first != 0 && words > PAIRED_WORDS {
            // Every product's X support is contained in the union of the pivot rows.
            active_x_words.clear();
            active_x_words.extend((0..words).filter(|&i| {
                panel_rows
                    .chunks_exact(row_words)
                    .any(|pivot| pivot[i] != 0)
            }));
            let pattern = |row: &[u64]| (row[word] >> shift) as u8;
            panel.build(panel_rows, panel_phases, &pattern, mask as u8, words);
            apply_target_ranges(targets, target_phases, words, |rows, phases| {
                panel.apply_sparse_x(rows, phases, pattern, mask as u8, words, &active_x_words);
            });
        } else if first != 0 {
            panel.apply(
                (panel_rows, panel_phases),
                (targets, target_phases),
                |row| (row[word] >> shift) as u8,
                mask as u8,
                words,
            );
        }
        end = first;
    }
}

// Each range owns its rows and their phases. Finish all ranges before the
// caller reuses the panel's immutable product table for the next pivots.
#[cfg(feature = "quadratic-stabilizer-index")]
fn apply_target_ranges(
    rows: &mut [u64],
    phases: &mut [u8],
    words: usize,
    apply: impl Fn(&mut [u64], &mut [u8]) + Sync,
) {
    #[cfg(not(target_arch = "wasm32"))]
    if words > PAIRED_WORDS && phases.len() >= WIDE_PANEL_ROWS {
        use rayon::prelude::*;
        use std::sync::OnceLock;

        // Share the four workers across panels, passes and concurrent builds.
        // If native threads are unavailable the calling thread can do the work.
        static POOL: OnceLock<Option<rayon::ThreadPool>> = OnceLock::new();
        if let Some(pool) =
            POOL.get_or_init(|| rayon::ThreadPoolBuilder::new().num_threads(4).build().ok())
        {
            let chunk = phases.len().div_ceil(pool.current_num_threads());
            pool.install(|| {
                rows.par_chunks_mut(chunk * 2 * words)
                    .zip(phases.par_chunks_mut(chunk))
                    .for_each(|(rows, phases)| apply(rows, phases));
            });
            return;
        }
    }
    #[cfg(target_arch = "wasm32")]
    let _ = words;
    apply(rows, phases);
}

struct Panel {
    products: Vec<u64>,
    phases: [u8; 1 << WIDE_PANEL_BITS],
    patterns: [u8; 1 << WIDE_PANEL_BITS],
    by_pattern: [usize; 1 << WIDE_PANEL_BITS],
}

impl Panel {
    fn new(rows: &PackedRows) -> Self {
        let bits = if rows.words == PAIRED_WORDS {
            PANEL_BITS
        } else {
            panel_bits(rows.phases.len(), false)
        };
        Self {
            products: vec![0; (1 << bits) * 2 * rows.words],
            phases: [0; 1 << WIDE_PANEL_BITS],
            patterns: [0; 1 << WIDE_PANEL_BITS],
            by_pattern: [0; 1 << WIDE_PANEL_BITS],
        }
    }

    fn reduce(
        &mut self,
        rows: &mut PackedRows,
        start: usize,
        end: usize,
        first: usize,
        second: Option<&mut Panel>,
    ) -> usize {
        let word = start / 64;
        let shift = start % 64;
        let panel_mask = (1 << (end - start)) - 1;
        let pattern = |row: &[u64]| (row[word] >> shift) as u16 & panel_mask;
        let words = rows.words;
        let row_words = 2 * words;
        // Each parity mask gives a column's bit after the pivots chosen so far.
        // Test it against the original row and materialize only the selected pivot.
        let mut masks: [u16; 2 * PANEL_BITS] = std::array::from_fn(|i| 1 << i);
        let mut pivots = [0; 2 * PANEL_BITS];
        let mut rank = first;
        let mut pivot_mask = 0;
        for column in (0..end - start).rev() {
            let bit = 1 << column;
            let test = masks[column];
            let Some(offset) = rows.data[rank * row_words..]
                .chunks_exact(row_words)
                .position(|row| (pattern(row) & test).count_ones() & 1 != 0)
            else {
                // Once the X rank is exhausted, entire remaining panels can be empty.
                if column + 1 == end - start
                    && rows.data[rank * row_words..]
                        .chunks_exact(row_words)
                        .all(|row| pattern(row) == 0)
                {
                    return rank;
                }
                continue;
            };
            rows.swap_rows(rank, rank + offset);
            let (earlier_rows, target) = rows.data.split_at_mut(rank * row_words);
            let (earlier_phases, phase) = rows.phases.split_at_mut(rank);
            let target = &mut target[..row_words];
            for (i, earlier) in earlier_rows[first * row_words..]
                .chunks_exact(row_words)
                .enumerate()
            {
                if pattern(target) & pivots[i] != 0 {
                    multiply_row(
                        target,
                        &mut phase[0],
                        earlier,
                        earlier_phases[first + i],
                        words,
                    );
                }
            }
            let reduced = pattern(target);
            for (i, mask) in masks[..column].iter_mut().enumerate() {
                if reduced & (1 << i) != 0 {
                    *mask ^= test;
                }
            }
            pivots[rank - first] = bit;
            pivot_mask |= bit;
            rank += 1;
        }
        if rank == first || rank == rows.phases.len() {
            return rank;
        }

        let (panel_rows, remaining) = rows.data.split_at_mut(rank * row_words);
        let (panel_phases, phases) = rows.phases.split_at_mut(rank);
        let panel_rows = &panel_rows[first * row_words..];
        let panel_phases = &panel_phases[first..];
        if let Some(second) = second.filter(|_| end - start > PANEL_BITS) {
            let high_count = pivots[..rank - first]
                .iter()
                .take_while(|&&p| p >= COMBINATIONS as u16)
                .count();
            self.apply_pair(
                second,
                (panel_rows, panel_phases),
                (remaining, phases),
                pattern,
                pivot_mask,
                high_count,
            );
        } else {
            #[cfg(all(feature = "quadratic-stabilizer-index", not(target_arch = "wasm32")))]
            if words > PAIRED_WORDS && phases.len() >= WIDE_PANEL_ROWS {
                let pattern = |r: &[u64]| pattern(r) as u8;
                self.build(panel_rows, panel_phases, &pattern, pivot_mask as u8, words);
                apply_target_ranges(remaining, phases, words, |rows, phases| {
                    self.apply_products(rows, phases, &pattern, pivot_mask as u8, words);
                });
                return rank;
            }
            self.apply(
                (panel_rows, panel_phases),
                (remaining, phases),
                |r| pattern(r) as u8,
                pivot_mask as u8,
                words,
            );
        }
        rank
    }

    fn apply_pair(
        &mut self,
        second: &mut Panel,
        (panel_rows, panel_phases): (&[u64], &[u8]),
        (remaining, phases): (&mut [u64], &mut [u8]),
        pattern: impl Fn(&[u64]) -> u16,
        pivot_mask: u16,
        high_count: usize,
    ) {
        // Apply two six-pivot tables in a single pass over each 32-word bit plane.
        let words = PAIRED_WORDS;
        let row_words = 2 * words;
        let (high, low) = panel_rows.split_at(high_count * row_words);
        let high_mask = (pivot_mask >> PANEL_BITS) as u8;
        let low_mask = pivot_mask as u8 & SUBSET_MASK;
        let high_pattern = |r: &[u64]| ((pattern(r) >> PANEL_BITS) as u8) & high_mask;
        let low_pattern = |r: &[u64]| (pattern(r) as u8) & low_mask;
        self.build(
            high,
            &panel_phases[..high_count],
            &high_pattern,
            high_mask,
            words,
        );
        second.build(
            low,
            &panel_phases[high_count..],
            &low_pattern,
            low_mask,
            words,
        );
        // A high-pivot product can also change the low panel's pivot bits.
        // Account for that before choosing the second product.
        for (target, phase) in remaining.chunks_exact_mut(row_words).zip(phases) {
            let selected = pattern(target) & pivot_mask;
            if selected == 0 {
                continue;
            }
            let high = self.by_pattern[usize::from(selected >> PANEL_BITS)];
            let first_product = &self.products[high * row_words..][..row_words];
            let low = second.by_pattern
                [usize::from((selected as u8 & SUBSET_MASK) ^ low_pattern(first_product))];
            let next_product = &second.products[low * row_words..][..row_words];
            let (x, z) = target.split_at_mut(words);
            let mut parity = 0;
            for i in 0..words {
                // The second product crosses the Z bits left by the first.
                let intermediate_z = z[i] ^ first_product[words + i];
                parity ^= (z[i] & first_product[i]) ^ (intermediate_z & next_product[i]);
                x[i] ^= first_product[i] ^ next_product[i];
                z[i] = intermediate_z ^ next_product[words + i];
            }
            *phase = (*phase
                + self.phases[high]
                + second.phases[low]
                + 2 * (parity.count_ones() as u8 & 1))
                & 3;
        }
    }

    fn apply(
        &mut self,
        (panel_rows, panel_phases): (&[u64], &[u8]),
        (remaining, phases): (&mut [u64], &mut [u8]),
        pattern: impl Fn(&[u64]) -> u8,
        pivot_mask: u8,
        words: usize,
    ) {
        self.build(panel_rows, panel_phases, &pattern, pivot_mask, words);
        // At 32 packed words the fixed trip count speeds up the row product.
        // Shorter rows benchmark better with the variable-length loop.
        if words == 32 {
            self.apply_products(remaining, phases, &pattern, pivot_mask, 32);
        } else {
            self.apply_products(remaining, phases, &pattern, pivot_mask, words);
        }
    }

    fn build(
        &mut self,
        panel_rows: &[u64],
        panel_phases: &[u8],
        pattern: &impl Fn(&[u64]) -> u8,
        pivot_mask: u8,
        words: usize,
    ) {
        let row_words = 2 * words;
        // Products are indexed by the pivot bits they clear. Build each
        // subset from an earlier subset plus one pivot, preserving its phase.
        let mut count = 1;
        for (pivot_index, (pivot, &phase)) in panel_rows
            .chunks_exact(row_words)
            .zip(panel_phases)
            .enumerate()
        {
            // The sign from crossing a subset's Z mask with this pivot's X mask
            // is the parity of the pairwise crossings for the selected rows.
            let mut crossings = 0usize;
            for (bit, older) in panel_rows[..pivot_index * row_words]
                .chunks_exact(row_words)
                .enumerate()
            {
                let overlap = older[words..]
                    .iter()
                    .zip(&pivot[..words])
                    .fold(0u64, |acc, (z, x)| acc ^ (z & x));
                crossings |= ((overlap.count_ones() as usize) & 1) << bit;
            }
            let pivot_pattern = pattern(pivot) & pivot_mask;
            let (previous, added) = self.products.split_at_mut(count * row_words);
            for (i, (previous, added)) in previous
                .chunks_exact(row_words)
                .zip(added.chunks_exact_mut(row_words))
                .enumerate()
            {
                let product = count + i;
                self.phases[product] =
                    (self.phases[i] + phase + 2 * ((i & crossings).count_ones() as u8 & 1)) & 3;
                for ((out, a), b) in added.iter_mut().zip(previous).zip(pivot) {
                    *out = a ^ b;
                }
                let cleared = self.patterns[i] ^ pivot_pattern;
                self.patterns[product] = cleared;
                self.by_pattern[usize::from(cleared)] = product;
            }
            count *= 2;
        }
    }

    #[cfg(feature = "quadratic-stabilizer-index")]
    fn apply_sparse_x(
        &self,
        targets: &mut [u64],
        phases: &mut [u8],
        pattern: impl Fn(&[u64]) -> u8,
        mask: u8,
        words: usize,
        active_x: &[usize],
    ) {
        let stride = 2 * words;
        for (target, phase) in targets.chunks_exact_mut(stride).zip(phases) {
            let selected = pattern(target) & mask;
            if selected == 0 {
                continue;
            }
            let id = self.by_pattern[usize::from(selected)];
            let product = &self.products[id * stride..][..stride];
            let (px, pz) = product.split_at(words);
            let (x, z) = target.split_at_mut(words);
            let mut crossing = 0;
            for &i in active_x {
                crossing ^= z[i] & px[i];
                x[i] ^= px[i];
            }
            for (target_z, product_z) in z.iter_mut().zip(pz) {
                *target_z ^= product_z;
            }
            *phase = (*phase + self.phases[id] + 2 * ((crossing.count_ones() & 1) as u8)) & 3;
        }
    }

    #[inline(always)]
    fn apply_products(
        &self,
        remaining: &mut [u64],
        phases: &mut [u8],
        pattern: &impl Fn(&[u64]) -> u8,
        pivot_mask: u8,
        words: usize,
    ) {
        let row_words = 2 * words;
        for (target, phase) in remaining.chunks_exact_mut(row_words).zip(phases.iter_mut()) {
            let cleared = pattern(target) & pivot_mask;
            if cleared != 0 {
                let product = self.by_pattern[usize::from(cleared)];
                let offset = product * row_words;
                multiply_row(
                    target,
                    phase,
                    &self.products[offset..offset + row_words],
                    self.phases[product],
                    words,
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[cfg(feature = "quadratic-stabilizer-index")]
    #[test]
    fn wide_backward_products_preserve_phases_across_separated_x_words() {
        let words = PAIRED_WORDS + 1;
        let stride = 2 * words;
        // Two pivots in word 20. Each also has X support in a different lower word.
        // An odd number of higher rows exercises the final partial worker range.
        let higher = WIDE_PANEL_ROWS + 3;
        let mut pivots: Vec<_> = (0..higher).map(|i| 2111 - i).collect();
        pivots.extend([1281, 1280]);
        let mut rng = StdRng::seed_from_u64(73);
        let mut data = vec![0u64; pivots.len() * stride];
        for (i, row) in data.chunks_exact_mut(stride).enumerate() {
            row[pivots[i] / 64] = 1 << (pivots[i] % 64);
            for z in &mut row[words..] {
                *z = rng.gen();
            }
        }
        for (i, row) in data[..higher * stride].chunks_exact_mut(stride).enumerate() {
            row[20] = (i % 4) as u64;
        }
        data[higher * stride + 5] = 0x43;
        data[(higher + 1) * stride + 17] = 0xa5;
        let phases: Vec<u8> = (0..pivots.len()).map(|_| rng.gen_range(0..4)).collect();
        let mut expected = PackedRows {
            words,
            data: data.clone(),
            phases: phases.clone(),
        };
        let mut actual = PackedRows {
            words,
            data,
            phases,
        };
        // Descending pivot order matches the product-table construction. The
        // lower two rows already have distinct pivot bits within the panel.
        for i in higher..pivots.len() {
            let (targets, tail) = expected.data.split_at_mut(i * stride);
            for (j, target) in targets.chunks_exact_mut(stride).enumerate() {
                if target[pivots[i] / 64] & (1 << (pivots[i] % 64)) != 0 {
                    let phase = expected.phases[i];
                    multiply_row(
                        target,
                        &mut expected.phases[j],
                        &tail[..stride],
                        phase,
                        words,
                    );
                }
            }
        }
        reduce_above(&mut actual, &pivots);
        assert_eq!(actual.data, expected.data);
        assert_eq!(actual.phases, expected.phases);
    }

    #[test]
    fn blocked_reduction_preserves_scalar_rows_and_phases_with_missing_pivots() {
        let mut rng = StdRng::seed_from_u64(3492);
        for (wires, row_count) in [
            (256usize, 256),
            (257, 257),
            (321, 321),
            (1985, 256),
            (2113, 1025),
            (128, WIDE_PANEL_ROWS + 32),
        ] {
            let words = wires.div_ceil(64);
            let mut data: Vec<u64> = (0..2 * words * row_count).map(|_| rng.gen()).collect();
            for row in data.chunks_exact_mut(2 * words) {
                // Make some panel columns unavailable as pivots.
                for x in &mut row[..words] {
                    *x &= 0x7f7f_7f7f_7f7f_7f7f;
                }
                // Skip an empty panel before reaching further valid pivots.
                row[words - 2] &= (1u64 << 48) - 1;
                if wires % 64 != 0 {
                    let live = (1 << (wires % 64)) - 1;
                    row[words - 1] &= live;
                    row[2 * words - 1] &= live;
                }
            }
            let phases: Vec<u8> = (0..row_count).map(|_| rng.gen_range(0..4)).collect();
            let mut scalar = PackedRows {
                words,
                data: data.clone(),
                phases: phases.clone(),
            };
            let mut blocked = PackedRows {
                words,
                data,
                phases,
            };
            let rank = scalar.reduce(0, 0, (0..wires).rev());
            assert_eq!(reduce(&mut blocked, wires), rank, "{wires} wires");
            assert!(blocked.data == scalar.data, "row mismatch at {wires} wires");
            assert!(
                blocked.phases == scalar.phases,
                "phase mismatch at {wires} wires"
            );
        }
    }
}
