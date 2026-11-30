//! Four Russians multiplication of packed query rows by the phase matrix.

use super::{PackedTranslations, QuadraticIndex};
use crate::BasisIndex;

const PANEL_BITS: usize = 8;
const TABLE_ROWS: usize = 1 << PANEL_BITS;

impl PackedTranslations {
    pub(in super::super::super) fn quadratic_batch(
        &self,
        indices: &[BasisIndex],
        wires: usize,
    ) -> Option<Vec<Option<u8>>> {
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(rows) = self.adaptive_rows() {
            return rows.quadratic_batch(indices, wires);
        }
        let quadratic = self.quadratic.as_ref()?;
        if !is_dense_batch(indices, wires) {
            return None;
        }
        Some(self.batch_phases(indices, wires, quadratic))
    }

    fn batch_phases(
        &self,
        indices: &[BasisIndex],
        wires: usize,
        quadratic: &QuadraticIndex,
    ) -> Vec<Option<u8>> {
        let words = self.reference.len();
        let mut phases = vec![None; indices.len()];
        let mut deltas = Vec::new();
        let mut accepted = Vec::with_capacity(indices.len());
        let mut delta = vec![0; words];
        for (index, address) in indices.iter().enumerate() {
            if address.bits() <= wires as u64
                && self.supported_delta(address, &quadratic.constraints, &mut delta)
            {
                deltas.extend_from_slice(&delta);
                accepted.push(index);
            }
        }
        if accepted.is_empty() {
            return phases;
        }

        #[cfg(not(target_arch = "wasm32"))]
        if let Some(blocked) = &quadratic.blocked {
            deltas = blocked.time_solve(|| self.solve_coordinates(&mut deltas, blocked));
        }

        // If U contains each pair coefficient once, the quadratic bit is
        // (delta * U) dot delta. Accumulate the dot product as each panel's
        // contribution arrives, avoiding a second matrix of output rows.
        let mut overlap = vec![0u64; accepted.len()];
        let mut table = vec![0u64; TABLE_ROWS * words];
        for first in (0..wires).step_by(PANEL_BITS) {
            let word = first / 64;
            let shift = first % 64;
            let width = PANEL_BITS.min(wires - first);
            let patterns = 1 << width;
            let tail = words - word;
            self.fill_panel(&mut table[..patterns * tail], first, width, quadratic);
            for (delta, overlap) in deltas.chunks_exact(words).zip(&mut overlap) {
                let code = (delta[word] >> shift) as usize & (patterns - 1);
                let product = &table[code * tail..(code + 1) * tail];
                *overlap ^= product
                    .iter()
                    .zip(&delta[word..])
                    .fold(0, |parity, (coefficient, bit)| parity ^ (coefficient & bit));
            }
        }

        let (low, high) = self.linear_planes(words);
        for ((delta, overlap), output) in deltas.chunks_exact(words).zip(overlap).zip(accepted) {
            let linear = delta
                .iter()
                .zip(&low)
                .zip(&high)
                .map(|((&bits, low), high)| {
                    (bits & low).count_ones() + 2 * (bits & high).count_ones()
                })
                .fold(0u32, u32::wrapping_add);
            phases[output] = Some(((linear & 3) as u8 + 2 * (overlap.count_ones() & 1) as u8) & 3);
        }
        phases
    }

    fn fill_panel(
        &self,
        table: &mut [u64],
        first: usize,
        width: usize,
        quadratic: &QuadraticIndex,
    ) {
        let words = self.reference.len();
        let word = first / 64;
        let tail = words - word;
        table[..tail].fill(0);
        for bit in 0..width {
            let pivot = first + bit;
            let half = (1 << bit) * tail;
            let (previous, remaining) = table.split_at_mut(half);
            let added = &mut remaining[..half];
            if let Some(row) = self.by_pivot[pivot] {
                let start = quadratic.row_offsets[row];
                let coefficients = &self.data[start..start + tail];
                for (src, dst) in previous
                    .chunks_exact(tail)
                    .zip(added.chunks_exact_mut(tail))
                {
                    for ((dst, src), coefficient) in dst.iter_mut().zip(src).zip(coefficients) {
                        *dst = src ^ coefficient;
                    }
                }
            } else {
                added.copy_from_slice(previous);
            }
        }
    }

    fn linear_planes(&self, words: usize) -> (Vec<u64>, Vec<u64>) {
        let mut low = vec![0; words];
        let mut high = vec![0; words];
        for (wire, row) in self.by_pivot.iter().enumerate() {
            if let Some(row) = row {
                let phase = self.phases[*row] as u64;
                low[wire / 64] |= (phase & 1) << (wire % 64);
                high[wire / 64] |= (phase >> 1) << (wire % 64);
            }
        }
        (low, high)
    }
}

fn is_dense_batch(indices: &[BasisIndex], wires: usize) -> bool {
    if indices.len() < 256 {
        return false;
    }
    const SAMPLES: usize = 8;
    indices
        .iter()
        .step_by(indices.len() / SAMPLES)
        .take(SAMPLES)
        .filter(|index| {
            index.bits() <= wires as u64
                && index
                    .iter_u64_digits()
                    .map(|word| word.count_ones() as usize)
                    .sum::<usize>()
                    >= wires / 4
        })
        .count()
        > SAMPLES / 2
}
