//! An affine support and quadratic phase for near-full-rank packed rows.
use super::{highest_bit, PackedTranslations, INLINE_WORDS};
use crate::BasisIndex;

mod batch;

#[derive(Debug, Clone)]
pub(super) struct SupportConstraint {
    wire: usize,
    pivots: Vec<u64>,
}

impl PackedTranslations {
    /// The X half must already be reduced on the pivot wires. Nonpivot
    /// bits then depend linearly on the selected pivot bits.
    pub(in super::super) fn with_quadratic_phase(mut self) -> Self {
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

        for (row, phase) in self.data.chunks_exact_mut(2 * words).zip(&mut self.phases) {
            let z = &mut row[words..];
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
        }
        self.quadratic = Some(constraints);
        self
    }

    pub(super) fn quadratic_phase(
        &self,
        index: &BasisIndex,
        constraints: &[SupportConstraint],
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
        if !self.supported_delta(index, constraints, delta) {
            return None;
        }

        let mut phase = 0;
        for (word, &selected) in delta.iter().enumerate().rev() {
            let mut remaining = selected;
            while remaining != 0 {
                let bit = 63 - remaining.leading_zeros() as usize;
                let row = self.by_pivot[64 * word + bit].expect("only pivot bits remain");
                let start = (2 * row + 1) * words;
                let z = &self.data[start..start + words];
                // Include each pair once, when processing its lower pivot.
                let local = z[word] & (selected ^ remaining);
                let pairs =
                    parity(&z[word + 1..], &delta[word + 1..]) ^ (local.count_ones() & 1) as u8;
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
