//! Packed row elimination for stabilizers with crowded X columns.

use super::super::packed_lookup::basis_index;
use super::{BasisIndex, PackedTranslations, StabilizerState};

use std::borrow::Cow;

mod panels;

pub(super) fn build(state: Cow<'_, StabilizerState>) -> (BasisIndex, PackedTranslations) {
    let wires = state.wires;
    let words = state.words_per_half;
    let mut workspace = PackedRows::from_state(state);

    // Column-sparse states never enter this workspace. Keep small dense
    // states on the scalar reducer to avoid constructing a product table.
    let rank = if wires >= 256 {
        panels::reduce(&mut workspace, wires)
    } else {
        workspace.reduce(0, 0, (0..wires).rev())
    };
    let mut reference = vec![0; words];
    debug_assert!(workspace.phases[rank..].iter().all(|phase| phase % 2 == 0));
    let reference_index = if workspace.phases[rank..].iter().any(|&phase| phase != 0) {
        let constraints_end = workspace.reduce(rank, words, 0..wires);
        debug_assert_eq!(constraints_end, wires);
        for (row, phase) in workspace.data[rank * 2 * words..]
            .chunks_exact(2 * words)
            .zip(&workspace.phases[rank..])
            .rev()
        {
            let z = &row[words..];
            let parity = z
                .iter()
                .zip(&reference)
                .fold(0, |parity, (z, bits)| parity ^ (z & bits));
            if (parity.count_ones() & 1) as u8 != phase / 2 {
                let (word, &mask) = z.iter().enumerate().find(|(_, mask)| **mask != 0).unwrap();
                reference[word] |= 1 << mask.trailing_zeros();
            }
        }
        basis_index(&reference)
    } else {
        BasisIndex::default()
    };

    #[cfg(feature = "quadratic-stabilizer-index")]
    let use_quadratic = wires - rank <= 8;
    #[cfg(feature = "quadratic-stabilizer-index")]
    if use_quadratic {
        let pivots: Vec<_> = workspace.data[..rank * 2 * words]
            .chunks_exact(2 * words)
            .map(|row| super::super::packed_lookup::highest_bit(&row[..words]))
            .collect();
        panels::reduce_above(&mut workspace, &pivots);
    }

    workspace.data.truncate(rank * 2 * words);
    workspace.phases.truncate(rank);
    if rank <= wires / 2 {
        // A crowded column can still belong to a low-rank X space.
        workspace.data.shrink_to_fit();
        workspace.phases.shrink_to_fit();
    }
    let translations = PackedTranslations::new(wires, reference, workspace.data, workspace.phases);
    #[cfg(feature = "quadratic-stabilizer-index")]
    let translations = if use_quadratic {
        translations.with_quadratic_phase()
    } else {
        translations
    };
    (reference_index, translations)
}

struct PackedRows {
    words: usize,
    data: Vec<u64>,
    phases: Vec<u8>,
}

impl PackedRows {
    fn from_state(mut state: Cow<'_, StabilizerState>) -> Self {
        let wires = state.wires;
        let words = state.words_per_half;
        let phases = (0..wires).map(|row| state.stabilizer_phase(row)).collect();
        let mut data = match &mut state {
            Cow::Borrowed(_) => vec![0; wires * 2 * words],
            Cow::Owned(state) => std::mem::take(&mut state.x),
        };

        // Every input column stores destabilizers then stabilizers. In owned
        // storage the X transpose reads only the second half of each column
        // and writes only the first half of each output row (same stride).
        // Once all X tiles are copied, Z can overwrite the second halves.
        let external_x = match &state {
            Cow::Borrowed(state) => Some(state.x.as_slice()),
            Cow::Owned(_) => None,
        };
        Self::transpose_plane(&mut data, external_x, wires, words, 0);
        Self::transpose_plane(&mut data, Some(&state.z), wires, words, words);
        Self {
            words,
            data,
            phases,
        }
    }

    fn transpose_plane(
        data: &mut [u64],
        source: Option<&[u64]>,
        wires: usize,
        words: usize,
        offset: usize,
    ) {
        let row_words = 2 * words;
        for row_word in 0..words {
            let row_start = row_word * 64;
            let height = (wires - row_start).min(64);
            for column_start in (0..wires).step_by(64) {
                let mut tile = [0; 64];
                let width = (wires - column_start).min(64);
                let start = column_start * row_words + words + row_word;
                let plane = source.unwrap_or(data);
                for (column, bits) in tile[..width].iter_mut().enumerate() {
                    *bits = plane[start + column * row_words];
                }
                transpose_tile(&mut tile);
                let word = offset + column_start / 64;
                for (row, &bits) in tile[..height].iter().enumerate() {
                    data[(row_start + row) * row_words + word] = bits;
                }
            }
        }
    }

    fn swap_rows(&mut self, first: usize, second: usize) {
        if first != second {
            let row_words = 2 * self.words;
            let (left, right) = self.data.split_at_mut(second * row_words);
            left[first * row_words..(first + 1) * row_words]
                .swap_with_slice(&mut right[..row_words]);
            self.phases.swap(first, second);
        }
    }

    fn reduce(
        &mut self,
        mut rank: usize,
        component_offset: usize,
        wires: impl Iterator<Item = usize>,
    ) -> usize {
        let row_words = 2 * self.words;
        for wire in wires {
            let word = component_offset + wire / 64;
            let mask = 1 << (wire % 64);
            let Some(offset) = self.data[rank * row_words..]
                .chunks_exact(row_words)
                .position(|row| row[word] & mask != 0)
            else {
                continue;
            };
            self.swap_rows(rank, rank + offset);
            let (pivot, targets) = self.data[rank * row_words..].split_at_mut(row_words);
            let pivot_phase = self.phases[rank];
            for (target, phase) in targets
                .chunks_exact_mut(row_words)
                .zip(&mut self.phases[rank + 1..])
            {
                if target[word] & mask != 0 {
                    multiply_row(target, phase, pivot, pivot_phase, self.words);
                }
            }
            rank += 1;
        }
        rank
    }
}

/// Multiply by the pivot on the right in the i^p X^x Z^z convention.
#[inline]
fn multiply_row(target: &mut [u64], phase: &mut u8, pivot: &[u64], pivot_phase: u8, words: usize) {
    let (target_x, target_z) = target.split_at_mut(words);
    let (pivot_x, pivot_z) = pivot.split_at(words);
    let mut parity = 0;
    for (((x, z), px), pz) in target_x.iter_mut().zip(target_z).zip(pivot_x).zip(pivot_z) {
        // Use the old target Z bits to account for crossing the pivot X bits.
        parity ^= *z & px;
        *x ^= px;
        *z ^= pz;
    }
    *phase = (*phase + pivot_phase + 2 * (parity.count_ones() & 1) as u8) & 3;
}

fn transpose_tile(tile: &mut [u64; 64]) {
    // At each step exchange one row-index bit with the matching column bit.
    let mut mask = 0x0000_0000_ffff_ffffu64;
    for shift in [32, 16, 8, 4, 2, 1] {
        for start in (0..64).step_by(2 * shift) {
            for row in start..start + shift {
                let other = row + shift;
                let swap = ((tile[row] >> shift) ^ tile[other]) & mask;
                tile[row] ^= swap << shift;
                tile[other] ^= swap;
            }
        }
        mask ^= mask << (shift / 2);
    }
}
