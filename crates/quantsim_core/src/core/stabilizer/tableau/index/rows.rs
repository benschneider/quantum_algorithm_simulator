//! Packed row elimination for stabilizers with crowded X columns.

use super::{BasisIndex, Pauli, StabilizerState};

pub(super) fn build(state: &StabilizerState) -> (BasisIndex, Vec<Pauli>) {
    let wires = state.wires;
    let words = state.words_per_half;
    let mut workspace = PackedRows::from_state(state);

    let rank = workspace.reduce(0, 0, (0..wires).rev());
    let translations = workspace.data[..rank * 2 * words]
        .chunks_exact(2 * words)
        .zip(&workspace.phases)
        .map(|(row, &phase)| {
            let (x, z) = row.split_at(words);
            Pauli {
                x: basis_index(x),
                z: basis_index(z),
                phase,
            }
        })
        .collect();

    debug_assert!(workspace.phases[rank..].iter().all(|phase| phase % 2 == 0));
    if workspace.phases[rank..].iter().all(|&phase| phase == 0) {
        return (BasisIndex::default(), translations);
    }

    let constraints_end = workspace.reduce(rank, words, 0..wires);
    debug_assert_eq!(constraints_end, wires);
    let mut reference = vec![0; words];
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
    (basis_index(&reference), translations)
}

fn basis_index(words: &[u64]) -> BasisIndex {
    BasisIndex::new(
        words
            .iter()
            .flat_map(|&word| [word as u32, (word >> 32) as u32])
            .collect(),
    )
}

struct PackedRows {
    words: usize,
    data: Vec<u64>,
    phases: Vec<u8>,
}

impl PackedRows {
    fn from_state(state: &StabilizerState) -> Self {
        let words = state.words_per_half;
        let row_words = 2 * words;
        let mut data = vec![0; state.wires * row_words];

        // Transpose 64×64 tiles of the stabilizer half. Gate evolution keeps
        // columns, while a dense pivot now reads and writes contiguous rows.
        for (offset, plane) in [(0, &state.x), (words, &state.z)] {
            for row_word in 0..words {
                let row_start = row_word * 64;
                let height = (state.wires - row_start).min(64);
                for column_start in (0..state.wires).step_by(64) {
                    let mut tile = [0; 64];
                    let width = (state.wires - column_start).min(64);
                    let start = column_start * row_words + words + row_word;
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
        Self {
            words,
            data,
            phases: (0..state.wires)
                .map(|row| state.stabilizer_phase(row))
                .collect(),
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
            let remaining = &mut self.data[rank * row_words..];
            let Some(offset) = remaining
                .chunks_exact(row_words)
                .position(|row| row[word] & mask != 0)
            else {
                continue;
            };
            if offset != 0 {
                let (first, rest) = remaining.split_at_mut(row_words);
                first.swap_with_slice(&mut rest[(offset - 1) * row_words..offset * row_words]);
                self.phases.swap(rank, rank + offset);
            }
            let (pivot, targets) = remaining.split_at_mut(row_words);
            let (pivot_x, pivot_z) = pivot.split_at(self.words);
            let pivot_phase = self.phases[rank];
            for (target, phase) in targets
                .chunks_exact_mut(row_words)
                .zip(&mut self.phases[rank + 1..])
            {
                if target[word] & mask == 0 {
                    continue;
                }
                let (target_x, target_z) = target.split_at_mut(self.words);
                // In target * pivot, use the old target Z bits for the sign.
                let mut parity = 0;
                for (((x, z), px), pz) in
                    target_x.iter_mut().zip(target_z).zip(pivot_x).zip(pivot_z)
                {
                    parity ^= *z & px;
                    *x ^= px;
                    *z ^= pz;
                }
                *phase = (*phase + pivot_phase + 2 * (parity.count_ones() & 1) as u8) & 3;
            }
            rank += 1;
        }
        rank
    }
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
