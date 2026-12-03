//! Parallel tiles that reproduce the sequential f64 sum of squared magnitudes.
use num_complex::Complex64;
use rayon::prelude::*;

fn accumulate(start: f64, values: &[Complex64]) -> f64 {
    values.iter().fold(start, |sum, z| sum + z.norm_sqr())
}

const TILE: usize = 1024;
const PARALLEL_MIN: usize = 1 << 18;
const MANTISSA_BITS: u32 = 52;
const FRACTION: u64 = (1 << MANTISSA_BITS) - 1;

// Inside a single normal binary exponent, adding a nonnegative term rounds
// to a fixed lattice. Translation by an even number of lattice units also
// preserves ties-to-even. Two trajectories therefore describe the entire
// tile for any incoming sum that stays within the same exponent.
#[derive(Clone)]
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

// Within one normal exponent, an addend advances the sum by a whole
// number of ULPs. Check it from both even and odd origins: adjacent
// endpoints prove the increment is independent of incoming parity.
// These integer increments can then be reduced in any order.
fn single_worker_sum(values: &[Complex64]) -> f64 {
    let mut total = 0.0_f64;
    for block in values.chunks(256) {
        let base = total.to_bits() & !FRACTION;
        if base == 0 || !total.is_finite() {
            total = accumulate(total, block);
            continue;
        }
        let even = f64::from_bits(base);
        let odd = f64::from_bits(base + 1);
        let mut units = 0u64;
        let mut exceptions = 0;
        for z in block {
            let term = z.norm_sqr();
            let end = (even + term).to_bits();
            let alt = (odd + term).to_bits();
            exceptions |= (end.wrapping_add(1) ^ alt) | ((alt ^ base) & !FRACTION);
            units = units.wrapping_add(end.wrapping_sub(base));
        }
        // Accepted terms each contribute at most 52 bits, so 256 of them
        // fit in u64. Replay ties, exceptional values and exponent crossings
        // from the true starting sum in their original order.
        if exceptions == 0 && units <= FRACTION - (total.to_bits() & FRACTION) {
            total = f64::from_bits(total.to_bits() + units);
        } else {
            total = accumulate(total, block);
        }
    }
    total
}

pub(super) fn sum(values: &[Complex64]) -> f64 {
    if values.len() < PARALLEL_MIN {
        return accumulate(0.0, values);
    }
    if rayon::current_num_threads() < 4 {
        return single_worker_sum(values);
    }
    // The estimates select exponents only. A wrong estimate or an exponent
    // crossing replays that tile from the actual running total.
    let sums = values
        .par_chunks(TILE)
        .map(|tile| accumulate(0.0, tile))
        .collect();
    from_tile_sums(values, sums)
}

// A previous ordered prefix is a hint for the next gate on a factor of
// the same width. The final fold always checks the true incoming sum.
#[derive(Clone)]
struct Tile {
    previous_prefix: f64,
    mass: f64,
    transfer: Transfer,
}

impl Tile {
    fn predict(&mut self, values: &[Complex64]) {
        let base = self.previous_prefix.to_bits() & !FRACTION;
        if base == 0 {
            self.mass = accumulate(0.0, values);
            self.transfer = Transfer::Add(self.mass);
            return;
        }
        // A sparse state can have thousands of consecutive empty tiles.
        // Three probes keep the SIMD zero check off the common dense path.
        if [
            values[0],
            values[values.len() / 2],
            values[values.len() - 1],
        ]
        .iter()
        .all(|z| *z == Complex64::ZERO)
            && values
                .iter()
                .fold(0u64, |bits, z| bits | z.re.to_bits() | z.im.to_bits())
                << 1
                == 0
        {
            self.mass = 0.0;
            self.transfer = Transfer::Add(0.0);
            return;
        }
        if let Some(units) = parity_independent_units(base, values) {
            let end = base + units;
            // Only exponent selection uses this estimate of the tile mass.
            self.mass = f64::from_bits(end) - f64::from_bits(base);
            self.transfer = Transfer::FixedSpacing {
                base,
                ends: [end, end + 1],
            };
            return;
        }
        let mut even = f64::from_bits(base);
        let mut odd = f64::from_bits(base + 1);
        let mut mass = 0.0;
        for z in values {
            let term = z.norm_sqr();
            mass += term;
            even += term;
            odd += term;
        }
        self.mass = mass;
        self.transfer = Transfer::FixedSpacing {
            base,
            ends: [even.to_bits(), odd.to_bits()],
        };
    }
}

// Within a single exponent, the first half-ULP tie makes the two trajectories'
// separation even. Later terms preserve that even separation. Adjacent final
// endpoints therefore certify that every increment was independent of parity;
// such increments can be summed across lanes in any order.
fn parity_independent_units(base: u64, values: &[Complex64]) -> Option<u64> {
    const LANES: usize = 4;
    let mut even = [f64::from_bits(base); LANES];
    let mut odd = [f64::from_bits(base + 1); LANES];
    debug_assert_eq!(values.len() % LANES, 0);
    for chunk in values.chunks_exact(LANES) {
        for i in 0..LANES {
            let term = chunk[i].norm_sqr();
            even[i] += term;
            odd[i] += term;
        }
    }
    let mut units = 0;
    for (even, odd) in even.into_iter().zip(odd) {
        let end = even.to_bits();
        if odd.to_bits() & !FRACTION != base || end.wrapping_add(1) != odd.to_bits() {
            return None;
        }
        units += end - base;
    }
    // When all increments vanished this exponent cannot certify zero mass.
    (0 < units && units < FRACTION).then_some(units)
}

#[derive(Default)]
pub(super) struct GateTiles(Vec<Tile>);

pub(super) fn uses_parallel_tiles(len: usize) -> bool {
    len >= PARALLEL_MIN && rayon::current_num_threads() >= 4
}

/// Finish each output tile's gate update and measure its mass on the same
/// worker, while its amplitudes are still in cache. The sums stay in address order.
pub(super) fn update_pairs_and_sum(
    values: &mut [Complex64],
    stride: usize,
    cache: &mut GateTiles,
    update: impl Fn(usize, &mut [Complex64], &mut [Complex64]) + Sync,
) -> f64 {
    if !uses_parallel_tiles(values.len()) {
        crate::core::engine::QuantumState::visit_pairs(values, stride, update);
        return sum(values);
    }

    let count = values.len() / TILE;
    // Reuse the previous output prefix at this address as the next exponent
    // estimate. Even a different factor of the same size is safe: the new
    // mass estimates select repairs, and the ordered fold validates them.
    let sums = &mut cache.0;
    if sums.len() != count {
        sums.clear();
        sums.extend((0..count).map(|i| Tile {
            previous_prefix: i as f64 / count as f64,
            mass: 0.0,
            transfer: Transfer::Add(0.0),
        }));
    }
    if stride < TILE {
        values
            .par_chunks_mut(TILE)
            .zip(sums.par_iter_mut())
            .enumerate()
            .for_each(|(tile_id, (tile, mass))| {
                for (i, pair) in tile.chunks_exact_mut(2 * stride).enumerate() {
                    let (lo, hi) = pair.split_at_mut(stride);
                    update(tile_id * TILE + i * 2 * stride, lo, hi);
                }
                mass.predict(tile);
            });
    } else {
        let half_tiles = stride / TILE;
        values
            .par_chunks_mut(2 * stride)
            .zip(sums.par_chunks_mut(2 * half_tiles))
            .enumerate()
            .for_each(|(pair_id, (pair, pair_sums))| {
                let (lo, hi) = pair.split_at_mut(stride);
                let (lo_sums, hi_sums) = pair_sums.split_at_mut(half_tiles);
                lo.par_chunks_mut(TILE)
                    .zip(hi.par_chunks_mut(TILE))
                    .zip(lo_sums.par_iter_mut().zip(hi_sums))
                    .enumerate()
                    .for_each(|(i, ((lo, hi), (lo_sum, hi_sum)))| {
                        update(pair_id * 2 * stride + i * TILE, lo, hi);
                        lo_sum.predict(lo);
                        hi_sum.predict(hi);
                    });
            });
    }
    let mut prefix = 0.0;
    let mut repairs = Vec::new();
    for (i, tile) in sums.iter_mut().enumerate() {
        let start = prefix;
        prefix += tile.mass;
        if start == 0.0 || tile.mass == 0.0 {
            // Tile zero always predicts from zero and computes its ordered mass.
            // A later first nonempty tile may have used a stale nonzero hint.
            let exact = if i != 0 && start == 0.0 && tile.mass != 0.0 {
                accumulate(0.0, &values[i * TILE..(i + 1) * TILE])
            } else {
                tile.mass
            };
            tile.transfer = Transfer::Add(exact);
        } else if !matches!(tile.transfer, Transfer::FixedSpacing {base, ..} if base == start.to_bits() & !FRACTION)
        {
            repairs.push((i, start, tile));
        }
    }
    repairs.into_par_iter().for_each(|(i, start, tile)| {
        tile.transfer = Transfer::measure(start, tile.mass, &values[i * TILE..(i + 1) * TILE]);
    });
    sums.iter_mut()
        .zip(values.chunks(TILE))
        .fold(0.0, |acc, (tile, chunk)| {
            tile.previous_prefix = acc;
            tile.transfer
                .apply(acc)
                .unwrap_or_else(|| accumulate(acc, chunk))
        })
}

fn from_tile_sums(values: &[Complex64], sums: Vec<f64>) -> f64 {
    let mut prefix = 0.0;
    let estimates = sums
        .into_iter()
        .map(|mass| {
            let start = prefix;
            prefix += mass;
            (start, mass)
        })
        .collect::<Vec<_>>();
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
    fn lane_transfers_match_ordered_addition_at_ties_and_bin_edges() {
        let half = Complex64::new(2.0_f64.powi(-27), 2.0_f64.powi(-27));
        let ulp = Complex64::new(2.0_f64.powi(-26), 0.0);
        let below = Complex64::new(2.0_f64.powi(-28), 0.0);
        let mut values = vec![below; 128];

        // Moving one half-ULP tie between lanes changes which input parity
        // rounds up. Whole ULP additions before and after it change parity.
        for tie_at in 0..=values.len() {
            for (i, z) in values.iter_mut().enumerate() {
                *z = if i == tie_at {
                    half
                } else if i % 3 == 0 {
                    ulp
                } else {
                    below
                };
            }
            let mut tile = Tile {
                previous_prefix: 1.0,
                mass: 0.0,
                transfer: Transfer::Add(0.0),
            };
            tile.predict(&values);
            for offset in [0, 1, 6, 7, FRACTION - 2, FRACTION - 1, FRACTION] {
                let start = f64::from_bits(1.0f64.to_bits() + offset);
                let expected = accumulate(start, &values);
                match tile.transfer.apply(start) {
                    Some(got) => assert_eq!(got.to_bits(), expected.to_bits()),
                    None => assert!(expected >= 2.0),
                }
            }
        }
        // Positive terms rounded away at the predicted exponent still have
        // nonzero mass, even if every signed-zero probe misses their location.
        values.fill(Complex64::new(-0.0, 0.0));
        values[17] = below;
        let mut tile = Tile {
            previous_prefix: 1.0,
            mass: 0.0,
            transfer: Transfer::Add(0.0),
        };
        tile.predict(&values);
        assert!(tile.mass > 0.0);
        assert_eq!(tile.transfer.apply(1.0), Some(1.0));
    }

    #[test]
    fn reuse_after_support_moves_preserves_the_first_nonempty_tile() {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let mut hints = GateTiles::default();
        let mut values = vec![Complex64::new(2.0f64.powi(-9), 0.0); 1 << 18];
        let mut check = |v: &mut [Complex64], stride| {
            let expected = accumulate(0.0, v);
            let got = pool.install(|| update_pairs_and_sum(v, stride, &mut hints, |_, _, _| {}));
            assert_eq!(got.to_bits(), expected.to_bits());
        };
        check(&mut values, 2);
        // The previous prefix at this tile is large enough that its ULP absorbs
        // the small imaginary component's probability. Its new true prefix is
        // zero, so reusing the approximate mass here changes the ordered sum.
        values.fill(Complex64::ZERO);
        let late = &mut values[12 * TILE..13 * TILE];
        late.fill(Complex64::new(2.0f64.powi(-10), 2.0f64.powi(-30)));
        let old_prefix = (12 * TILE) as f64 / (1u64 << 18) as f64;
        let rounded_from_old_prefix = accumulate(old_prefix, late) - old_prefix;
        assert_ne!(
            rounded_from_old_prefix.to_bits(),
            accumulate(0.0, late).to_bits()
        );
        check(&mut values, TILE);
        // Move the support to the first tile, then change the factor width.
        values.rotate_left(12 * TILE);
        check(&mut values, 1 << 17);
        values.resize(1 << 19, Complex64::ZERO);
        check(&mut values, 1 << 18);
    }

    #[test]
    fn predicted_transfers_repair_skew_and_preserve_late_support() {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let mut values = vec![Complex64::ZERO; 1 << 18];
        for shape in 0..5 {
            match shape {
                0 => (), // An entirely empty, unnormalized input.
                1 => {
                    values[11 * TILE].re = 2.0_f64.powi(-535);
                    values[20 * TILE..].fill(Complex64::new(0.005, 0.003));
                }
                2 => {
                    values[0] = Complex64::new(100.0, 0.0);
                    values[TILE..].fill(Complex64::new(0.0001, -0.0002));
                }
                3 => values[5 * TILE].re = f64::MAX,
                _ => values[24 * TILE].im = f64::NAN,
            }
            for stride in [16, TILE, values.len() / 2] {
                let got = pool.install(|| {
                    update_pairs_and_sum(
                        &mut values,
                        stride,
                        &mut GateTiles::default(),
                        |_, lo, hi| lo.swap_with_slice(hi),
                    )
                });
                let expected = accumulate(0.0, &values);
                assert!(got.to_bits() == expected.to_bits() || (got.is_nan() && expected.is_nan()));
            }
        }
    }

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
    fn integer_blocks_match_ordered_rounding() {
        let half = Complex64::new(2.0f64.powi(-27), 2.0f64.powi(-27));
        let ulp = Complex64::new(2.0f64.powi(-26), 0.0);
        let mut values = vec![Complex64::ZERO; 256 * 7 + 13];
        let check = |values: &[Complex64]| {
            let expected = accumulate(0.0, values);
            let got = single_worker_sum(values);
            if expected.is_nan() {
                assert!(got.is_nan());
            } else {
                assert_eq!(got.to_bits(), expected.to_bits());
            }
        };
        // Seed an exact 1.0, then cover increments from both starting parities,
        // including half-ULP ties, a zero block and a partial final block.
        values[0].re = 1.0;
        for i in 256..768 {
            values[i] = if i % 3 == 0 { half } else { ulp };
        }
        values[1023].re = 1.0; // The exponent changes at the end of this block.
        check(&values);
        let mut rng = 317u64;
        for z in &mut values {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            let r = (rng >> 11) as f64 / (1u64 << 53) as f64;
            *z = Complex64::new(r * 1e-4, (r - 0.3) * 1e-3);
        }
        check(&values);
        values[..256].fill(Complex64::new(2.0f64.powi(-534), 0.0));
        check(&values);
        values[513].re = f64::MAX;
        check(&values);
        values[769].im = f64::NAN;
        check(&values);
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
            for actual in [single_worker_sum(values), pool.install(|| sum(values))] {
                if expected.is_nan() {
                    assert!(actual.is_nan());
                } else {
                    assert_eq!(actual.to_bits(), expected.to_bits());
                }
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
