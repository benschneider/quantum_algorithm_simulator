//! Affine support and relative phases from the packed stabilizer columns.

use super::{packed_lookup::PackedTranslations, set_bits, Pauli, StabilizerState};
use crate::BasisIndex;
use std::ops::Range;

pub(super) mod rows;

#[derive(Clone, Copy)]
struct RowBit {
    word: usize,
    mask: u64,
}

impl RowBit {
    fn is_set(self, column: &[u64]) -> bool {
        column[self.word] & self.mask != 0
    }
}

#[derive(Debug, Clone)]
pub(super) enum Translations {
    Sparse(Vec<Pauli>),
    Packed(PackedTranslations),
}

pub(super) fn build(state: std::borrow::Cow<'_, StabilizerState>) -> (BasisIndex, Translations) {
    if has_crowded_x_columns(&state) {
        let (reference, translations) = rows::build(state);
        (reference, Translations::Packed(translations))
    } else {
        let (reference, translations) = build_from_columns(&state);
        (reference, Translations::Sparse(translations))
    }
}

fn has_crowded_x_columns(state: &StabilizerState) -> bool {
    if state.wires < 64 {
        return false;
    }
    // Sample evenly spaced columns before allocating a workspace. Sparse
    // states such as GHZ avoid a transpose and use the column fast path.
    let threshold = state.wires / 8;
    [state.wires / 4, state.wires / 2, state.wires - 1]
        .into_iter()
        .any(|wire| {
            let column = state.column(wire);
            state.x[column.start + state.words_per_half..column.end]
                .iter()
                .map(|word| word.count_ones() as usize)
                .sum::<usize>()
                >= threshold
        })
}

pub(super) fn build_from_columns(state: &StabilizerState) -> (BasisIndex, Vec<Pauli>) {
    let mut columns = StabilizerColumns::from_state(state);
    let wires = state.wires;
    let words = columns.words;
    let mut active = vec![u64::MAX; words];
    if wires % 64 != 0 {
        active[words - 1] = (1 << (wires % 64)) - 1;
    }
    let mut targets = vec![0; words];
    let mut translations = Vec::new();

    // Descending X pivots give each translator a unique highest bit.
    // Removing these pivots leaves only diagonal support constraints.
    for wire in (0..wires).rev() {
        let start = wire * words;
        if let Some(pivot) = take_pivot(&columns.x[start..start + words], &mut active, &mut targets)
        {
            columns.add_x_pivot(pivot, &targets);
            translations.push(columns.translation(pivot));
        }
    }

    // Zero already satisfies every surviving equation if all signs are positive.
    debug_assert!(active
        .iter()
        .zip(&columns.phase_low)
        .all(|(rows, low)| rows & low == 0));
    if active
        .iter()
        .zip(&columns.phase_high)
        .all(|(rows, high)| rows & high == 0)
    {
        return (BasisIndex::default(), translations);
    }

    let mut constraints = Vec::with_capacity(wires - translations.len());
    for wire in 0..wires {
        let start = wire * words;
        if let Some(pivot) = take_pivot(&columns.z[start..start + words], &mut active, &mut targets)
        {
            columns.add_z_pivot(wire, pivot, &targets);
            constraints.push((wire, pivot));
        }
    }
    debug_assert!(active.iter().all(|&word| word == 0));

    // For the diagonal rows, phase_high is the right-hand side of Z·b=p/2.
    // Solve high to low, XORing each chosen column into those right-hand sides.
    // Free bits stay zero, which gives the lowest supported basis index.
    let mut reference = BasisIndex::default();
    for (wire, pivot) in constraints.into_iter().rev() {
        if pivot.is_set(&columns.phase_high) {
            reference.set_bit(wire as u64, true);
            let start = wire * words;
            xor_rows(&mut columns.phase_high, &columns.z[start..start + words]);
        }
    }
    (reference, translations)
}

/// The remaining candidate rows stay in place. Removing a pivot from the
/// active mask protects it from subsequent row operations.
fn take_pivot(column: &[u64], active: &mut [u64], targets: &mut [u64]) -> Option<RowBit> {
    for ((target, &column), &active) in targets.iter_mut().zip(column).zip(active.iter()) {
        *target = column & active;
    }
    let row = set_bits(targets).next()?;
    let pivot = RowBit {
        word: row / 64,
        mask: 1 << (row % 64),
    };
    active[pivot.word] ^= pivot.mask;
    targets[pivot.word] ^= pivot.mask;
    Some(pivot)
}

struct StabilizerColumns {
    words: usize,
    x: Vec<u64>,
    z: Vec<u64>,
    phase_low: Vec<u64>,
    phase_high: Vec<u64>,
}

impl StabilizerColumns {
    fn from_state(state: &StabilizerState) -> Self {
        let words = state.words_per_half;
        let stabilizers = |plane: &[u64]| {
            let mut packed = Vec::with_capacity(state.wires * words);
            for column in plane.chunks_exact(2 * words) {
                packed.extend_from_slice(&column[words..]);
            }
            packed
        };
        Self {
            words,
            x: stabilizers(&state.x),
            z: stabilizers(&state.z),
            phase_low: state.phase_low[words..].to_vec(),
            phase_high: state.phase_high[words..].to_vec(),
        }
    }

    fn add_x_pivot(&mut self, pivot: RowBit, targets: &[u64]) {
        let Some(span) = nonzero_span(targets) else {
            return;
        };
        let targets = &targets[span.clone()];
        let pivot_low = pivot.is_set(&self.phase_low);
        let pivot_high = pivot.is_set(&self.phase_high);
        let high = &mut self.phase_high[span.clone()];

        // In target * pivot, Z_target crossing X_pivot contributes a minus
        // sign per shared wire. Read the Z bit before XORing the pivot into it.
        for (x, z) in self
            .x
            .chunks_exact_mut(self.words)
            .zip(self.z.chunks_exact_mut(self.words))
        {
            match (pivot.is_set(x), pivot.is_set(z)) {
                (true, true) => {
                    for (((x, z), high), target) in x[span.clone()]
                        .iter_mut()
                        .zip(&mut z[span.clone()])
                        .zip(high.iter_mut())
                        .zip(targets)
                    {
                        *high ^= *z & target;
                        *x ^= target;
                        *z ^= target;
                    }
                }
                (true, false) => {
                    for (((x, z), high), target) in x[span.clone()]
                        .iter_mut()
                        .zip(&z[span.clone()])
                        .zip(high.iter_mut())
                        .zip(targets)
                    {
                        *high ^= z & target;
                        *x ^= target;
                    }
                }
                (false, true) => xor_rows(&mut z[span.clone()], targets),
                (false, false) => {}
            }
        }

        // Add the pivot's phase modulo four, including the low-bit carry.
        if pivot_low {
            for ((low, high), target) in self.phase_low[span]
                .iter_mut()
                .zip(high.iter_mut())
                .zip(targets)
            {
                *high ^= *low & target;
                *low ^= target;
            }
        }
        if pivot_high {
            xor_rows(high, targets);
        }
    }

    fn add_z_pivot(&mut self, wire: usize, pivot: RowBit, targets: &[u64]) {
        debug_assert!(!pivot.is_set(&self.phase_low));
        let Some(span) = nonzero_span(targets) else {
            return;
        };
        let targets = &targets[span.clone()];
        // The active rows are diagonal and have zero Z bits before this pivot.
        for column in self.z[wire * self.words..].chunks_exact_mut(self.words) {
            if pivot.is_set(column) {
                xor_rows(&mut column[span.clone()], targets);
            }
        }
        if pivot.is_set(&self.phase_high) {
            xor_rows(&mut self.phase_high[span], targets);
        }
    }

    fn translation(&self, pivot: RowBit) -> Pauli {
        let read_mask = |plane: &[u64]| {
            let digits = plane
                .chunks(32 * self.words)
                .map(|block| {
                    block
                        .chunks_exact(self.words)
                        .enumerate()
                        .fold(0u32, |word, (bit, column)| {
                            word | (u32::from(pivot.is_set(column)) << bit)
                        })
                })
                .collect();
            BasisIndex::new(digits)
        };
        Pauli {
            x: read_mask(&self.x),
            z: read_mask(&self.z),
            phase: u8::from(pivot.is_set(&self.phase_low))
                | (u8::from(pivot.is_set(&self.phase_high)) << 1),
        }
    }
}

fn nonzero_span(words: &[u64]) -> Option<Range<usize>> {
    let start = words.iter().position(|&word| word != 0)?;
    let end = words.iter().rposition(|&word| word != 0).unwrap() + 1;
    Some(start..end)
}

fn xor_rows(column: &mut [u64], mask: &[u64]) {
    for (column, mask) in column.iter_mut().zip(mask) {
        *column ^= mask;
    }
}
