//! Parallel tiles that reproduce the sequential f64 sum of squared magnitudes.
use num_complex::Complex64;
use rayon::prelude::*;

fn accumulate(start: f64, values: &[Complex64]) -> f64 {
    values.iter().fold(start, |sum, z| sum + z.norm_sqr())
}

const TILE: usize = 8192;
const MANTISSA_BITS: u32 = 52;
const FRACTION: u64 = (1 << MANTISSA_BITS) - 1;

// Inside a single normal binary exponent, adding a nonnegative term rounds
// to a fixed lattice. Translation by an even number of lattice units also
// preserves ties-to-even. Two trajectories therefore describe the entire
// tile for any incoming sum that stays within the same exponent.
enum Transfer {
    // The incoming sum is zero, or the tile consists entirely of zero terms.
    Add(f64),
    FixedSpacing { base: u64, ends: [u64; 2] },
}

impl Transfer {
    fn measure(estimate: f64, tile_sum: f64, values: &[Complex64]) -> Self {
        if estimate == 0.0 || tile_sum == 0.0 {
            return Self::Add(tile_sum);
        }
        let base = estimate.to_bits() & !FRACTION;
        let mut even = f64::from_bits(base);
        let mut odd = f64::from_bits(base + 1);
        for z in values {
            let term = z.norm_sqr();
            even += term;
            odd += term;
        }
        Self::FixedSpacing {
            base,
            ends: [even.to_bits(), odd.to_bits()],
        }
    }

    fn apply(&self, start: f64) -> Option<f64> {
        let (base, ends) = match *self {
            Self::Add(term) => return Some(start + term),
            Self::FixedSpacing { base, ends } => (base, ends),
        };
        let bits = start.to_bits();
        if base == 0 || !start.is_finite() || bits & !FRACTION != base {
            return None;
        }
        let parity = bits & 1;
        let end = ends[parity as usize];
        if end & !FRACTION != base {
            return None;
        }
        let translated = bits + (end - (base + parity));
        (translated & !FRACTION == base).then(|| f64::from_bits(translated))
    }
}

pub(super) fn sum(values: &[Complex64]) -> f64 {
    if values.len() < 1 << 18 || rayon::current_num_threads() < 4 {
        return accumulate(0.0, values);
    }
    // The estimates select exponents only. A wrong estimate or an exponent
    // crossing replays that tile from the actual running total.
    let mut estimates: Vec<_> = values
        .par_chunks(TILE)
        .map(|chunk| (0.0, accumulate(0.0, chunk)))
        .collect();
    let mut prefix = 0.0;
    for (start, tile_sum) in &mut estimates {
        *start = prefix;
        prefix += *tile_sum;
    }
    let tiles: Vec<_> = values
        .par_chunks(TILE)
        .zip(estimates)
        .map(|(chunk, (start, tile_sum))| Transfer::measure(start, tile_sum, chunk))
        .collect();
    tiles
        .iter()
        .zip(values.chunks(TILE))
        .fold(0.0, |acc, (tile, chunk)| {
            tile.apply(acc).unwrap_or_else(|| accumulate(acc, chunk))
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn half_ulp_ties_follow_the_incoming_parity() {
        // Squaring both components and adding gives exactly half an ulp at 1.
        let x = 2.0f64.powi(-27);
        let values = [Complex64::new(x, x); 17];
        let tile = Transfer::measure(1.25, accumulate(0.0, &values), &values);
        for offset in [0, 1, 100, 101, FRACTION - 1] {
            let start = f64::from_bits(1.0f64.to_bits() + offset);
            assert_eq!(
                tile.apply(start).unwrap().to_bits(),
                accumulate(start, &values).to_bits()
            );
        }
        let last = f64::from_bits(2.0f64.to_bits() - 1);
        assert_eq!(tile.apply(last), None);
        assert_eq!(accumulate(last, &values), 2.0);
        assert_eq!(tile.apply(0.5), None);
    }

    #[test]
    fn parallel_tiles_match_the_scalar_fold_across_scales_and_gaps() {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let mut values = vec![Complex64::ZERO; (1 << 19) + 17];
        // Exercise subnormal squared magnitudes, then cross into normal values.
        values[TILE + 1].re = 2.0f64.powi(-535);
        values[3 * TILE].im = 2.0f64.powi(-510);
        let mut rng = 19u64;
        for chunk in values[4 * TILE..].chunks_mut(TILE) {
            for value in chunk.iter_mut().step_by(3) {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                let r = (rng >> 11) as f64 / (1u64 << 53) as f64;
                *value = Complex64::new(r * 1e-4, (r - 0.5) * 1e-6);
            }
        }
        let check = |values: &[Complex64]| {
            let expected = accumulate(0.0, values);
            let actual = pool.install(|| sum(values));
            if expected.is_nan() {
                assert!(actual.is_nan());
            } else {
                assert_eq!(actual.to_bits(), expected.to_bits());
            }
        };
        check(&values);
        values.fill(Complex64::ZERO);
        check(&values);
        values[8 * TILE].re = f64::MAX;
        check(&values);
        values[9 * TILE].im = f64::NAN;
        check(&values);
    }
}
