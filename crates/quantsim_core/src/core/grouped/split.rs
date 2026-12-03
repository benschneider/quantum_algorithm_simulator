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
            if let Some(remaining) = self.remaining_retry_entries() {
                let factor = &self.factors[index];
                // Splitting a factor wider than two wires needs a temporary
                // half-size remainder. Keeping it joined is still exact.
                if factor.wires.len() > 2 && factor.amplitudes().len() / 2 > remaining {
                    break;
                }
            }
            // A successful split changes the remaining factor's indices and amplitudes.
            match self.factors[index].split_singleton(pivot.take(), self.next_order)? {
                Some(single) => {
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
    ) -> Result<Option<Factor>, String> {
        let FactorState::Group(values) = &self.state else {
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
            return Ok(Some(Factor {
                order,
                wires: SmallVec::from_buf([self.wires.remove(bit)]),
                state: FactorState::Single(Wire::from_factor(pair)),
            }));
        }
        Ok(None)
    }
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
