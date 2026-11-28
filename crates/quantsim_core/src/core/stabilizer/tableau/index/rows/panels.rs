//! Group dense X pivots so a target row is multiplied once per panel.

use super::{multiply_row, PackedRows};

const PANEL_BITS: usize = 6;
const COMBINATIONS: usize = 1 << PANEL_BITS;
const MIN_ROWS: usize = 128;

pub(super) fn reduce(rows: &mut PackedRows, wires: usize) -> usize {
    let mut workspace = Panel::new(rows);
    let mut end = wires;
    let mut rank = 0;
    while end != 0 && rows.phases.len() - rank >= MIN_ROWS {
        // Keep each panel inside a single packed X word.
        let start = (end - 1) / 64 * 64;
        let start = start.max(end.saturating_sub(PANEL_BITS));
        rank = workspace.reduce(rows, start, end, rank);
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
    let mut end = pivots.len();
    while end != 0 {
        let low = pivots[end - 1];
        let word = low / 64;
        let shift = low % 64;
        let limit = (low + PANEL_BITS).min((word + 1) * 64);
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
            mask |= (bit >> shift) as u8;
            let (higher, lower) = panel_rows.split_at_mut(i * row_words);
            let (higher_phases, lower_phases) = panel_phases.split_at_mut(i);
            let pivot = &lower[..row_words];
            for (target, phase) in higher.chunks_exact_mut(row_words).zip(higher_phases) {
                if target[word] & bit != 0 {
                    multiply_row(target, phase, pivot, lower_phases[0], words);
                }
            }
        }

        if first != 0 {
            panel.apply(
                (panel_rows, panel_phases),
                (targets, target_phases),
                |row| (row[word] >> shift) as u8,
                mask,
                words,
            );
        }
        end = first;
    }
}

struct Panel {
    residuals: Vec<u8>,
    products: Vec<u64>,
    phases: [u8; COMBINATIONS],
    patterns: [u8; COMBINATIONS],
    by_pattern: [usize; COMBINATIONS],
}

impl Panel {
    fn new(rows: &PackedRows) -> Self {
        Self {
            residuals: vec![0; rows.phases.len()],
            products: vec![0; COMBINATIONS * 2 * rows.words],
            phases: [0; COMBINATIONS],
            patterns: [0; COMBINATIONS],
            by_pattern: [0; COMBINATIONS],
        }
    }

    fn reduce(&mut self, rows: &mut PackedRows, start: usize, end: usize, first: usize) -> usize {
        let word = start / 64;
        let shift = start % 64;
        let panel_mask = (1 << (end - start)) - 1;
        let pattern = |row: &[u64]| (row[word] >> shift) as u8 & panel_mask;
        let words = rows.words;
        let row_words = 2 * words;
        for (residual, row) in self.residuals[first..]
            .iter_mut()
            .zip(rows.data[first * row_words..].chunks_exact(row_words))
        {
            *residual = pattern(row);
        }

        // Select pivots using the byte-sized residuals. Only the selected
        // pivot row itself needs its earlier full-width updates immediately.
        let mut pivots = [0; PANEL_BITS];
        let mut rank = first;
        let mut pivot_mask = 0;
        for bit in (0..end - start).rev() {
            let bit = 1 << bit;
            let Some(offset) = self.residuals[rank..].iter().position(|&p| p & bit != 0) else {
                continue;
            };
            rows.swap_rows(rank, rank + offset);
            self.residuals.swap(rank, rank + offset);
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
            let reduced = self.residuals[rank];
            debug_assert_eq!(pattern(target), reduced);
            for remaining in &mut self.residuals[rank + 1..] {
                if *remaining & bit != 0 {
                    *remaining ^= reduced;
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
        self.apply(
            (&panel_rows[first * row_words..], &panel_phases[first..]),
            (remaining, phases),
            pattern,
            pivot_mask,
            words,
        );
        rank
    }

    fn apply(
        &mut self,
        (panel_rows, panel_phases): (&[u64], &[u8]),
        (remaining, phases): (&mut [u64], &mut [u8]),
        pattern: impl Fn(&[u64]) -> u8,
        pivot_mask: u8,
        words: usize,
    ) {
        let row_words = 2 * words;
        // Products are indexed by the pivot bits they clear. Build each
        // subset from an earlier subset plus one pivot, preserving its phase.
        let mut count = 1;
        for (pivot, &phase) in panel_rows.chunks_exact(row_words).zip(panel_phases) {
            let pivot_pattern = pattern(pivot) & pivot_mask;
            let (previous, added) = self.products.split_at_mut(count * row_words);
            for (i, (previous, added)) in previous
                .chunks_exact(row_words)
                .zip(added.chunks_exact_mut(row_words))
                .enumerate()
            {
                let product = count + i;
                self.phases[product] =
                    write_product(added, previous, pivot, self.phases[i] + phase, words);
                let cleared = self.patterns[i] ^ pivot_pattern;
                self.patterns[product] = cleared;
                self.by_pattern[usize::from(cleared)] = product;
            }
            count *= 2;
        }

        for (target, phase) in remaining.chunks_exact_mut(row_words).zip(phases) {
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

// Write each table entry in one pass over its inputs. The Z bits of the
// previous product supply the sign from crossing the new pivot's X bits.
#[inline]
fn write_product(
    output: &mut [u64],
    previous: &[u64],
    pivot: &[u64],
    phase_sum: u8,
    words: usize,
) -> u8 {
    let (output_x, output_z) = output.split_at_mut(words);
    let (previous_x, previous_z) = previous.split_at(words);
    let (pivot_x, pivot_z) = pivot.split_at(words);
    for ((output, previous), pivot) in output_x.iter_mut().zip(previous_x).zip(pivot_x) {
        *output = previous ^ pivot;
    }
    let mut parity = 0;
    for (((output, previous), px), pz) in output_z
        .iter_mut()
        .zip(previous_z)
        .zip(pivot_x)
        .zip(pivot_z)
    {
        parity ^= previous & px;
        *output = previous ^ pz;
    }
    (phase_sum + 2 * (parity.count_ones() & 1) as u8) & 3
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn blocked_reduction_preserves_scalar_rows_and_phases_with_missing_pivots() {
        let mut rng = StdRng::seed_from_u64(3492);
        for wires in [256usize, 257, 321] {
            let words = wires.div_ceil(64);
            let mut data: Vec<u64> = (0..2 * words * wires).map(|_| rng.gen()).collect();
            for row in data.chunks_exact_mut(2 * words) {
                // Make some panel columns unavailable as pivots.
                for x in &mut row[..words] {
                    *x &= 0x7f7f_7f7f_7f7f_7f7f;
                }
                if wires % 64 != 0 {
                    let live = (1 << (wires % 64)) - 1;
                    row[words - 1] &= live;
                    row[2 * words - 1] &= live;
                }
            }
            let phases: Vec<u8> = (0..wires).map(|_| rng.gen_range(0..4)).collect();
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
