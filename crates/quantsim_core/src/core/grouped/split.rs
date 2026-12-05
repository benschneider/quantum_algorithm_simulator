use super::{reserve_group, Factor, FactorState, GroupedState, Wire};
use num_complex::Complex64;
use smallvec::SmallVec;

impl GroupedState {
    pub(super) fn split_singletons(
        &mut self,
        index: usize,
        mut pivot: Option<usize>,
    ) -> Result<(), String> {
        loop {
            let factor = &mut self.factors[index];
            let tight = self.dense_budget.is_some_and(|budget| {
                factor.wires.len() > 2
                    && (factor.amplitudes().len() / 2 * size_of::<Complex64>()) as u64
                        > budget.limit - budget.live
            });
            if tight && self.dense_budget.is_some_and(|b| b.retry) {
                break;
            }
            let before = self.dense_budget.map(|_| factor.state.dense_bytes());
            // A successful split changes the remaining factor's indices and amplitudes.
            match factor.split_singleton(pivot.take(), self.next_order, tight)? {
                Some(single) => {
                    if let (Some(budget), Some(before)) = (&mut self.dense_budget, before) {
                        budget.live = budget.live - before + factor.state.dense_bytes();
                    }
                    self.wire_locations[single.wires[0] as usize] = self.factors.len() as u32;
                    self.next_order += 1;
                    self.factors.push(single);
                }
                None => break,
            }
        }
        Ok(())
    }
}

impl Factor {
    fn split_singleton(
        &mut self,
        pivot: Option<usize>,
        order: usize,
        in_place: bool,
    ) -> Result<Option<Factor>, String> {
        let FactorState::Group(values) = &mut self.state else {
            return Ok(None);
        };
        // Each wire defines a 2 x N matrix, with one row for each bit value.
        // A largest-amplitude pivot lies in a nonzero row and bounds the
        // magnitude of the other row's candidate multiplier by one.
        let pivot = pivot.unwrap_or_else(|| largest_amplitude(values));
        for bit in 0..self.wires.len() {
            let mask = 1 << bit;
            let pivot_bit = pivot & mask;
            let row = (0..values.len()).filter(|i| i & mask == pivot_bit);
            let ratio = values[pivot ^ mask] / values[pivot];
            // Require the second row to reproduce every stored complex entry.
            // Even a tiny nonzero residual keeps the group together.
            if !row.clone().all(|i| values[i] * ratio == values[i ^ mask]) {
                continue;
            }
            let scale = 1.0_f64.hypot(ratio.norm());
            let mut pair = [Complex64::from(1.0 / scale), ratio / scale];
            if pivot_bit != 0 {
                pair.swap(0, 1);
            }
            // The pivot branch of the detached wire is real and positive.
            // Its original phase stays in the remaining amplitudes.
            if in_place {
                // Each source index is >= its destination. Preserve factor
                // order, arithmetic and the sampler without another allocation.
                for (dest, source) in row.enumerate() {
                    values[dest] = values[source] * scale;
                }
                values.truncate(values.len() / 2);
            } else {
                let mut rest = row.map(|i| values[i] * scale);
                self.state = if self.wires.len() == 2 {
                    FactorState::Single(Wire::from_factor([
                        rest.next().expect("two-entry row"),
                        rest.next().expect("two-entry row"),
                    ]))
                } else {
                    let (_, mut remainder) = reserve_group(self.wires.len() - 1)?;
                    remainder.extend(rest);
                    FactorState::Group(remainder)
                };
            }
            return Ok(Some(Factor {
                order,
                wires: SmallVec::from_buf([self.wires.remove(bit)]),
                state: FactorState::Single(Wire::from_factor(pair)),
            }));
        }
        Ok(None)
    }
}

// For a separable wire one row is a single complex multiple of the other.
// An open quadrant shared by a pair requires a positive real part in that
// multiplier; opposite quadrants require a negative real part. Quarter turns
// constrain the imaginary part in the same way. Reversing the two rows
// preserves a contradiction. These sign tests also hold for rounded complex
// multiplication: one output component is a sum of same-sign products.
#[cfg(not(target_arch = "wasm32"))]
pub(super) fn all_wires_have_conflicting_phases(
    values: &[Complex64],
    width: usize,
    norm: f64,
) -> bool {
    fn quadrant(z: Complex64) -> Option<u32> {
        if z.re == 0.0 || z.im == 0.0 {
            return None;
        }
        Some(match (z.re.is_sign_negative(), z.im.is_sign_negative()) {
            (false, false) => 0,
            (true, false) => 1,
            (true, true) => 2,
            (false, true) => 3,
        })
    }

    (0..width).all(|bit| {
        let mask = 1 << bit;
        let mut phases = 0u8;
        // Spread at most 32 pairs across the factor. An inconclusive wire
        // falls back to the full pivot and proportionality check.
        (0..32usize).any(|i| {
            let index = i.wrapping_mul(0x9e3779b9) & (values.len() - 1);
            let (Some(a), Some(b)) = (
                quadrant(values[index & !mask] / norm),
                quadrant(values[index | mask] / norm),
            ) else {
                return false;
            };
            phases |= 1 << (b.wrapping_sub(a) & 3);
            phases & (phases >> 2) != 0
        })
    })
}

// Norms are finite after a successful update. On ties the last index wins,
// matching Iterator::max_by and keeping the same decomposition and sample order.
fn maximum(values: impl Iterator<Item = Complex64>) -> (usize, f64) {
    let mut best = (0, -1.0);
    for (index, value) in values.enumerate() {
        let score = value.norm_sqr();
        if score >= best.1 {
            best = (index, score);
        }
    }
    best
}

#[cfg(not(target_arch = "wasm32"))]
const TILE: usize = 4096;

#[cfg(not(target_arch = "wasm32"))]
fn tile_pivot(tiles: impl rayon::iter::IndexedParallelIterator<Item = (usize, f64)>) -> usize {
    use rayon::prelude::*;
    tiles
        .enumerate()
        .map(|(i, (offset, score))| (i * TILE + offset, score))
        .max_by(|(i, a), (j, b)| a.total_cmp(b).then(i.cmp(j)))
        .unwrap()
        .0
}

#[cfg(not(target_arch = "wasm32"))]
pub(super) fn divide_and_find_pivot(values: &mut [Complex64], norm: f64) -> usize {
    use rayon::prelude::*;
    tile_pivot(values.par_chunks_mut(TILE).map(|chunk| {
        maximum(chunk.iter_mut().map(|value| {
            *value /= norm;
            *value
        }))
    }))
}

fn largest_amplitude(values: &[Complex64]) -> usize {
    #[cfg(not(target_arch = "wasm32"))]
    if values.len() >= 1 << super::DENSE_FACTOR_WIRES {
        use rayon::prelude::*;
        return tile_pivot(
            values
                .par_chunks(TILE)
                .map(|chunk| maximum(chunk.iter().copied())),
        );
    }
    maximum(values.iter().copied()).0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn quadrant_witness_keeps_every_product_wire() {
        let z = Complex64::new;
        let multipliers = [z(0.13, 0.97), z(-1.1, 0.3), z(-0.7, -1.3), z(0.0, -1.0)];
        // CZ phases on neighboring occupied bits, and a quarter turn on
        // each occupied bit. Flipping any wire gives two opposed phase turns.
        let quadrants = [z(1.0, 0.5), z(-0.5, 1.0), z(-1.0, -0.5), z(0.5, -1.0)];
        let mut values: Vec<_> = (0..32u32)
            .map(|word| {
                let turns = word.count_ones() + 2 * (word & (word >> 1)).count_ones();
                quadrants[(turns % 4) as usize]
            })
            .collect();
        assert!(all_wires_have_conflicting_phases(&values, 5, 1.0));
        for bit in 0..5 {
            for multiplier in multipliers {
                let mut product = values.clone();
                for i in 0..product.len() {
                    if i & (1 << bit) == 0 {
                        product[i | (1 << bit)] = product[i] * multiplier;
                    }
                }
                assert!(!all_wires_have_conflicting_phases(&product, 5, 1.0));
            }
        }
        for v in &mut values {
            v.im = f64::from_bits(1).copysign(v.im);
        }
        // The imaginary components round to signed zero after division.
        assert!(!all_wires_have_conflicting_phases(&values, 5, 4.0));
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn fused_pivot_uses_the_rounded_quotients() {
        let mut values = vec![Complex64::ZERO; 1 << 16];
        values[TILE - 1] = Complex64::new(0.25, 0.7);
        values[TILE] = Complex64::new(f64::from_bits(0.25_f64.to_bits() - 1), 0.7);
        assert_eq!(largest_amplitude(&values), TILE - 1);

        let norm = f64::from_bits(1.0_f64.to_bits() - 1);
        let mut expected = values.clone();
        for value in &mut expected {
            *value /= norm;
        }
        assert_eq!(largest_amplitude(&expected), TILE);
        assert_eq!(divide_and_find_pivot(&mut values, norm), TILE);
        assert_eq!(values, expected);
    }

    #[test]
    fn largest_amplitude_keeps_last_tie_across_tiles() {
        let mut values = vec![Complex64::ZERO; 1 << 16];
        for index in [4095, 4096, 32768, 60001] {
            values[index] = Complex64::new(0.0, -1.0);
        }
        assert_eq!(largest_amplitude(&values), 60001);
        values[3] = Complex64::new(2.0, 0.0);
        assert_eq!(largest_amplitude(&values), 3);
    }
}
