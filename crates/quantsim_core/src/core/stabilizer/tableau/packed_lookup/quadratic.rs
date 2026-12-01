//! An affine support and quadratic phase for near-full-rank packed rows.
use super::{highest_bit, PackedTranslations, INLINE_WORDS};
use crate::BasisIndex;

mod batch;
#[cfg(not(target_arch = "wasm32"))]
mod blocked;

#[derive(Debug, Clone)]
pub(super) struct SupportConstraint {
    wire: usize,
    pivots: Vec<u64>,
}

#[derive(Debug, Clone)]
pub(super) struct QuadraticIndex {
    #[cfg(not(target_arch = "wasm32"))]
    blocked: Option<blocked::BlockedRows>,
    constraints: Vec<SupportConstraint>,
    row_offsets: Vec<usize>,
}

impl QuadraticIndex {
    // X rows are in reduced form: their only pivot bit is the pivot itself.
    // The constraints give every other set bit. Recreate rows in their
    // original descending order for the existing seeded sampler.
    pub(super) fn x_masks(&self, by_pivot: &[Option<usize>]) -> Vec<BasisIndex> {
        by_pivot
            .iter()
            .enumerate()
            .rev()
            .filter(|(_, row)| row.is_some())
            .map(|(pivot, _)| {
                let mut x = BasisIndex::default();
                x.set_bit(pivot as u64, true);
                for constraint in &self.constraints {
                    if constraint.pivots[pivot / 64] & (1 << (pivot % 64)) != 0 {
                        x.set_bit(constraint.wire as u64, true);
                    }
                }
                x
            })
            .collect()
    }
}

impl PackedTranslations {
    /// The X half must already be reduced on the pivot wires. Nonpivot
    /// bits then depend linearly on the selected pivot bits.
    pub(in super::super) fn with_quadratic_phase(mut self) -> Self {
        self.compact_quadratic_phase();
        self
    }

    fn compact_quadratic_phase(&mut self) {
        let words = self.reference.len();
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

        for row in self.data.chunks_exact(2 * words) {
            let x = &row[..words];
            let pivot = highest_bit(x);
            for constraint in &mut constraints {
                if x[constraint.wire / 64] & (1 << (constraint.wire % 64)) != 0 {
                    constraint.pivots[pivot / 64] |= 1 << (pivot % 64);
                }
            }
        }

        let mut row_offsets = Vec::with_capacity(self.rank());
        let mut write = 0;
        for (row, phase) in self.phases.iter_mut().enumerate() {
            let start = row * 2 * words;
            let pivot = highest_bit(&self.data[start..start + words]);
            let z_start = start + words;
            let z_end = z_start + words;
            let z = &mut self.data[z_start..z_end];
            // Applying a row to the reference contributes this linear term.
            *phase = (*phase + 2 * parity(z, &self.reference)) & 3;
            // Substitute each nonpivot bit's parity of the earlier pivot
            // choices. The resulting Z mask gives the pair coefficients.
            for constraint in &constraints {
                let word = constraint.wire / 64;
                let bit = 1 << (constraint.wire % 64);
                if z[word] & bit != 0 {
                    z[word] ^= bit;
                    for (coefficient, pivots) in z.iter_mut().zip(&constraint.pivots) {
                        *coefficient ^= pivots;
                    }
                }
            }
            // Copy the useful tail over already-consumed rows in the reduction
            // workspace. Only higher pivot bits contribute to this row's phase.
            let word = pivot / 64;
            z[word] &= !(u64::MAX >> (63 - pivot % 64));
            row_offsets.push(write);
            self.data.copy_within(z_start + word..z_end, write);
            write += words - word;
        }
        self.data.truncate(write);
        self.data.shrink_to_fit();
        self.quadratic = Some(QuadraticIndex {
            #[cfg(not(target_arch = "wasm32"))]
            blocked: None,
            constraints,
            row_offsets,
        });
    }

    pub(super) fn quadratic_phase(
        &self,
        index: &BasisIndex,
        quadratic: &QuadraticIndex,
    ) -> Option<u8> {
        let words = self.reference.len();
        let mut inline = [0; INLINE_WORDS];
        let mut heap;
        let delta = if words <= INLINE_WORDS {
            &mut inline[..words]
        } else {
            heap = vec![0; words];
            &mut heap
        };
        if !self.supported_delta(index, &quadratic.constraints, delta) {
            return None;
        }

        #[cfg(not(target_arch = "wasm32"))]
        let coordinates;
        #[cfg(not(target_arch = "wasm32"))]
        let delta: &[u64] = if let Some(blocked) = &quadratic.blocked {
            coordinates = blocked.time_solve(|| self.scalar_coordinates(delta, blocked));
            &coordinates
        } else {
            delta
        };

        let mut phase = 0;
        for (word, &selected) in delta.iter().enumerate().rev() {
            let mut remaining = selected;
            while remaining != 0 {
                let bit = 63 - remaining.leading_zeros() as usize;
                let row = self.by_pivot[64 * word + bit].expect("only pivot bits remain");
                let start = quadratic.row_offsets[row];
                let z = &self.data[start..start + words - word];
                let pairs = parity(z, &delta[word..]);
                phase = (phase + self.phases[row] + 2 * pairs) & 3;
                remaining ^= 1 << bit;
            }
        }
        Some(phase)
    }
    fn supported_delta(
        &self,
        index: &BasisIndex,
        constraints: &[SupportConstraint],
        delta: &mut [u64],
    ) -> bool {
        delta.copy_from_slice(&self.reference);
        for (delta, bits) in delta.iter_mut().zip(index.iter_u64_digits()) {
            *delta ^= bits;
        }
        for constraint in constraints {
            let word = constraint.wire / 64;
            let bit = 1 << (constraint.wire % 64);
            if (delta[word] & bit != 0) != (parity(delta, &constraint.pivots) != 0) {
                return false;
            }
            delta[word] &= !bit;
        }

        true
    }
}

fn parity(a: &[u64], b: &[u64]) -> u8 {
    let overlap = a
        .iter()
        .zip(b)
        .fold(0u64, |parity, (a, b)| parity ^ (a & b));
    (overlap.count_ones() & 1) as u8
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compacted_rows_store_only_their_upper_word_tails() {
        let wires = 257usize;
        let words = wires.div_ceil(64);
        let mut rows = vec![0; 2 * words * wires];
        for (pivot, row) in (0..wires).rev().zip(rows.chunks_exact_mut(2 * words)) {
            row[pivot / 64] = 1 << (pivot % 64);
        }
        let packed = PackedTranslations::new(wires, vec![0; words], rows, vec![0; wires])
            .with_quadratic_phase();
        let expected_words: usize = (0..wires).map(|pivot| words - pivot / 64).sum();
        assert_eq!(packed.data.len(), expected_words);
        assert!(packed.data.capacity() < 2 * words * wires);
    }
}
