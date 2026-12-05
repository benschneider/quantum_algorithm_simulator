//! Parallel tiles that reproduce the sequential f64 sum of squared magnitudes.
use super::mass::{ordered_sum, FRACTION};
use super::schedule::{parallel_update, PARALLEL_MIN};
use num_complex::Complex64;
use rayon::prelude::*;

// The transfer and its validation depend only on the rounded nonnegative
// term at each address, shared by both amplitude representations.
pub(super) trait Magnitude: Default + std::ops::AddAssign + Copy + Send + Sync {
    fn square(self) -> f64;
    fn bits(self) -> u64;
    fn serial(values: &mut [Self]) -> f64;
    fn resume(start: f64, values: &mut [Self]) -> f64;
    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    fn pair(a: Self, b: Self) -> [f64; 2] {
        [a.square(), b.square()]
    }
}

impl Magnitude for Complex64 {
    fn square(self) -> f64 {
        self.norm_sqr()
    }
    fn bits(self) -> u64 {
        self.re.to_bits() | self.im.to_bits()
    }
    fn serial(values: &mut [Self]) -> f64 {
        ordered_sum(values)
    }
    fn resume(start: f64, values: &mut [Self]) -> f64 {
        super::mass::resume_ordered_sum(start, values)
    }
    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    fn pair(a: Self, b: Self) -> [f64; 2] {
        super::mass::norm_pair(a, b)
    }
}

impl Magnitude for f64 {
    fn square(self) -> f64 {
        self * self
    }
    fn bits(self) -> u64 {
        self.to_bits()
    }
    fn serial(values: &mut [Self]) -> f64 {
        Self::resume(0.0, values)
    }
    fn resume(start: f64, values: &mut [Self]) -> f64 {
        super::mass::resume_real(start, values)
    }
}

fn accumulate<V: Magnitude>(start: f64, values: &[V]) -> f64 {
    values.iter().fold(start, |sum, z| sum + z.square())
}

const TILE: usize = 1024;
const SHORT_TILE: usize = TILE / 2;

// When there are few tiles per worker, the highest target bit leaves
// even fewer independent pairs. Shorter tiles can help, provided
// workers can actually run concurrently. The capacity is a scheduling
// hint only, sampled once per evolution when a short tile is considered.
fn host_parallelism() -> usize {
    std::thread::available_parallelism().map_or(1, |n| n.get())
}
impl GateTiles {
    #[inline(always)]
    pub(super) fn use_ordered_pairs(&mut self, len: usize) -> bool {
        if len == 1 << super::schedule::PAIR_POOL_WIRES {
            self.medium_pairs_seen = self.medium_pairs_seen.saturating_add(1);
            super::schedule::medium_pairs(len)
        } else {
            len >= 1 << super::DENSE_FACTOR_WIRES
        }
    }

    fn update_tile(&mut self, len: usize, workers: usize) -> usize {
        if len / TILE <= 16 * workers
            && workers <= *self.capacity.get_or_insert_with(host_parallelism)
        {
            SHORT_TILE
        } else {
            TILE
        }
    }
}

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
    fn measure<V: Magnitude>(estimate: f64, tile_sum: f64, values: &[V]) -> Self {
        if estimate == 0.0 || tile_sum == 0.0 {
            return Self::Add(tile_sum);
        }
        let base = estimate.to_bits() & !FRACTION;
        let mut even = f64::from_bits(base);
        let mut odd = f64::from_bits(base + 1);
        for z in values {
            let term = z.square();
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

pub(super) fn sum<V: Magnitude>(values: &mut [V]) -> f64 {
    if !uses_parallel_tiles(values.len()) {
        return V::serial(values);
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
    fn predict<V: Magnitude>(&mut self, values: &[V]) {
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
        .all(|z| z.bits() << 1 == 0)
            && values.iter().fold(0u64, |bits, z| bits | z.bits()) << 1 == 0
        {
            self.mass = 0.0;
            self.transfer = Transfer::Add(0.0);
            return;
        }
        if let Some(ends) = predicted_ends(base, values) {
            // This difference is an estimate for selecting exponents.
            // Transfer::apply checks the actual incoming sum.
            self.mass = f64::from_bits(ends[0]) - f64::from_bits(base);
            self.transfer = Transfer::FixedSpacing { base, ends };
            return;
        }
        let mut even = f64::from_bits(base);
        let mut odd = f64::from_bits(base + 1);
        let mut mass = 0.0;
        for z in values {
            let term = z.square();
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

#[cfg(not(all(target_arch = "aarch64", target_feature = "neon")))]
fn predicted_ends<V: Magnitude>(base: u64, values: &[V]) -> Option<[u64; 2]> {
    use super::mass::{independent_units, LANES};
    debug_assert_eq!(values.len() % LANES, 0);
    let blocks = values
        .as_chunks::<LANES>()
        .0
        .iter()
        .map(|v| v.map(|z| z.square()));
    let units = independent_units(base, blocks)?;
    // When all increments vanished this exponent cannot certify zero mass.
    (0 < units && units < FRACTION).then(|| [base + units, base + units + 1])
}

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
use segment_ends as predicted_ends;

// In one binade, an even integer translation in ULPs commutes with
// round-to-nearest-even. Each contiguous segment therefore needs just
// two endpoints. Compose their increments in address order, choosing
// the parity at the *start of each segment*. This includes ties.
#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
fn segment_ends<V: Magnitude>(base: u64, values: &[V]) -> Option<[u64; 2]> {
    if values.len() == SHORT_TILE {
        segment_transfer::<V, SHORT_TILE>(base, values)
    } else {
        segment_transfer::<V, TILE>(base, values)
    }
}

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
fn segment_transfer<V: Magnitude, const N: usize>(base: u64, values: &[V]) -> Option<[u64; 2]> {
    const SEGMENTS: usize = 8;
    let len = N / SEGMENTS;
    const { assert!(N.is_multiple_of(SEGMENTS) && SEGMENTS.is_multiple_of(2)) };
    if base == 0 || base >= f64::INFINITY.to_bits() {
        return None;
    }
    debug_assert_eq!(base & FRACTION, 0);
    let block: &[V; N] = values.try_into().ok()?;
    let mut even = [f64::from_bits(base); SEGMENTS];
    let mut odd = [f64::from_bits(base + 1); SEGMENTS];
    // Visit one vector's worth of consecutive inputs per segment.
    // Adding them separately, in increasing index order, preserves
    // both rounded trajectories including ties within a pair.
    let step = const {
        let size = std::mem::size_of::<V>();
        assert!(size == 8 || size == 16);
        let step = 16 / size;
        assert!((N / SEGMENTS).is_multiple_of(step));
        step
    };
    for offset in 0..len / step {
        for k in (0..SEGMENTS).step_by(2) {
            for j in 0..step {
                let i = offset * step + j;
                let [a, b] = V::pair(block[k * len + i], block[(k + 1) * len + i]);
                even[k] += a;
                odd[k] += a;
                even[k + 1] += b;
                odd[k + 1] += b;
            }
        }
    }
    // Nonnegative terms imply monotone paths. The odd endpoint bounds
    // the even endpoint. Reject local and composed exponent crossings.
    let mut ends = [base, base + 1];
    for j in 0..SEGMENTS {
        if odd[j].to_bits() & !FRACTION != base {
            return None;
        }
        for x in &mut ends {
            let parity = *x & 1;
            *x += (if parity == 0 { even[j] } else { odd[j] }).to_bits() - (base + parity);
        }
    }
    // A rounded zero increment can hide positive mass at a smaller base.
    (ends[0] > base && ends[1] & !FRACTION == base).then_some(ends)
}

#[derive(Default)]
pub(super) struct GateTiles {
    pub(super) medium_pairs_seen: u8,
    capacity: Option<usize>,
    tiles: Vec<Tile>,
}

pub(super) fn uses_parallel_tiles(len: usize) -> bool {
    len >= PARALLEL_MIN && rayon::current_num_threads() >= 4
}

/// Finish each output tile's gate update and measure its mass on the same
/// worker, while its amplitudes are still in cache. The sums stay in address order.
pub(super) fn update_pairs<V: Magnitude>(
    values: &mut [V],
    stride: usize,
    min_span: usize,
    cache: &mut GateTiles,
    restore: bool,
    update: impl Fn(usize, &mut [V], &mut [V]) + Sync,
) -> f64 {
    if !parallel_update(values.len()) && !super::schedule::medium_pairs(values.len()) {
        debug_assert!(!restore);
        crate::core::engine::QuantumState::visit_pair_spans(values, stride, min_span, update);
        return sum(values);
    }

    let tile_size = cache.update_tile(values.len(), rayon::current_num_threads());
    let count = values.len() / tile_size;
    // Reuse the previous output prefix at this address as the next exponent
    // estimate. Even a different factor of the same size is safe: the new
    // mass estimates select repairs, and the ordered fold validates them.
    let sums = &mut cache.tiles;
    if sums.len() != count {
        sums.clear();
        sums.extend((0..count).map(|i| Tile {
            previous_prefix: i as f64 / count as f64,
            mass: 0.0,
            transfer: Transfer::Add(0.0),
        }));
    }
    // The serial small-factor fold adds +0 to each component before
    // squaring. Keep that convention when changing worker count.
    let predict = |mass: &mut Tile, tile: &mut [V]| {
        if restore {
            for z in tile.iter_mut() {
                *z += V::default();
            }
        }
        mass.predict(tile);
    };
    if stride < tile_size {
        values
            .par_chunks_mut(tile_size)
            .zip(sums.par_iter_mut())
            .enumerate()
            .for_each(|(tile_id, (tile, mass))| {
                for (i, pair) in tile.chunks_exact_mut(2 * stride).enumerate() {
                    let (lo, hi) = pair.split_at_mut(stride);
                    update(tile_id * tile_size + i * 2 * stride, lo, hi);
                }
                predict(mass, tile);
            });
    } else {
        let half_tiles = stride / tile_size;
        values
            .par_chunks_mut(2 * stride)
            .zip(sums.par_chunks_mut(2 * half_tiles))
            .enumerate()
            .for_each(|(pair_id, (pair, pair_sums))| {
                let (lo, hi) = pair.split_at_mut(stride);
                let (lo_sums, hi_sums) = pair_sums.split_at_mut(half_tiles);
                let span = tile_size.max(min_span);
                let n = span / tile_size;
                lo.par_chunks_mut(span)
                    .zip(hi.par_chunks_mut(span))
                    .zip(lo_sums.par_chunks_mut(n).zip(hi_sums.par_chunks_mut(n)))
                    .enumerate()
                    .for_each(|(i, ((lo, hi), (lo_sums, hi_sums)))| {
                        update(pair_id * 2 * stride + i * span, lo, hi);
                        for (tile, sum) in lo.chunks_exact_mut(tile_size).zip(lo_sums) {
                            predict(sum, tile);
                        }
                        for (tile, sum) in hi.chunks_exact_mut(tile_size).zip(hi_sums) {
                            predict(sum, tile);
                        }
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
                accumulate(0.0, &values[i * tile_size..(i + 1) * tile_size])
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
        tile.transfer = Transfer::measure(
            start,
            tile.mass,
            &values[i * tile_size..(i + 1) * tile_size],
        );
    });
    sums.iter_mut()
        .zip(values.chunks_mut(tile_size))
        .fold(0.0, |acc, (tile, chunk)| {
            tile.previous_prefix = acc;
            tile.transfer
                .apply(acc)
                .unwrap_or_else(|| V::resume(acc, chunk))
        })
}

fn from_tile_sums<V: Magnitude>(values: &[V], sums: Vec<f64>) -> f64 {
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

    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    #[test]
    fn paired_segment_endpoints_keep_real_ties_in_address_order() {
        let base = 0.5f64.to_bits();
        // The first square rounds to one lattice unit, the next is
        // exactly half a unit. Reversing their order can change the sum.
        let unit = std::f64::consts::FRAC_1_SQRT_2 * 2f64.powi(-26);
        let half = -2f64.powi(-27);
        for n in [SHORT_TILE, TILE] {
            let mut row = vec![-0.; n];
            for i in 0..n {
                let j = (i + 1) % n;
                row[i] = unit;
                row[j] = half;
                let expected =
                    [base, base + 1].map(|b| accumulate(f64::from_bits(b), &row).to_bits());
                assert_eq!(segment_ends(base, &row), Some(expected));
                row[i] = -0.;
                row[j] = -0.;
            }
        }
    }

    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    #[test]
    fn contiguous_transfers_preserve_ties_inside_and_between_segments() {
        let base = 1.0f64.to_bits();
        let half = Complex64::new(2f64.powi(-27), 2f64.powi(-27));
        let unit = Complex64::new(2f64.powi(-26), 0.);
        let mut values = vec![unit; TILE];
        for pos in 0..TILE {
            values[pos] = half;
            values[(pos + 1) % TILE] = half;
            let ends = segment_ends(base, &values).expect("ties fit in the starting exponent");
            for (parity, &end) in ends.iter().enumerate() {
                assert_eq!(
                    end,
                    accumulate(f64::from_bits(base + parity as u64), &values).to_bits()
                );
            }
            let transfer = Transfer::FixedSpacing { base, ends };
            for offset in [
                2,
                17,
                FRACTION - 1025,
                FRACTION - 1024,
                FRACTION - 1023,
                FRACTION - 1,
            ] {
                let start = f64::from_bits(base + offset);
                let expected = accumulate(start, &values).to_bits();
                match transfer.apply(start) {
                    Some(actual) => assert_eq!(actual.to_bits(), expected),
                    None => assert_ne!(expected & !FRACTION, base),
                }
            }
            values[pos] = unit;
            values[(pos + 1) % TILE] = unit;
        }
    }

    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    #[test]
    fn contiguous_transfers_reject_crossings_and_uncertain_zero_mass() {
        let base = 1.0f64.to_bits();
        let mut values = vec![Complex64::new(-0.0, 0.0); TILE];
        values[TILE - 1] = Complex64::new(2f64.powi(-27), 0.);
        assert!(segment_ends(base, &values).is_none());
        // Each segment fits, but their combined mass crosses the exponent.
        values.fill(Complex64::new(1. / 32., 0.));
        assert!(segment_ends(base, &values).is_none());
        values.fill(Complex64::ZERO);
        values[TILE - 1] = Complex64::ONE;
        assert!(segment_ends(base, &values).is_none());
        assert!(segment_ends(base, &values[..TILE - 1]).is_none());
        values[TILE - 1] = Complex64::new(f64::INFINITY, 0.);
        assert!(segment_ends(base, &values).is_none());
        for invalid in [0, f64::INFINITY.to_bits()] {
            assert!(segment_ends(invalid, &values).is_none());
        }
    }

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
    fn earlier_pair_tiles_keep_small_factor_zero_signs() {
        let len = 1 << super::super::schedule::PAIR_POOL_WIRES;
        for workers in [1, 2, 3, 4, 5, 8] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            pool.install(|| {
                let mut tiles = GateTiles::default();
                for stride in [1, TILE, len / 2] {
                    let mut v = vec![Complex64::new(-0., -0.); len];
                    v[len - 1].re = -1.;
                    let mass = super::super::dense::update_pairs_and_sum::<false>(
                        &mut v,
                        stride,
                        1,
                        &mut tiles,
                        |_, _, _| {},
                    );
                    assert_eq!(mass, 1.);
                    assert_eq!(v[len - 1].re, -1.);
                    assert!(v[..len - 1].iter().all(|z| z.re.to_bits() == 0));
                    assert!(v.iter().all(|z| z.im.to_bits() == 0));
                    assert_eq!(!tiles.tiles.is_empty(), (2..=4).contains(&workers));
                }
            });
        }
    }

    #[test]
    fn small_pools_fuse_pairs_at_the_factor_threshold() {
        let min = 1 << super::super::DENSE_FACTOR_WIRES;
        for workers in [1, 2, 3] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            pool.install(|| {
                for len in [min / 4, min / 2, min, PARALLEL_MIN] {
                    let fused = workers > 1 && len >= min / 2;
                    let mut tiles = GateTiles::default();
                    let mut values: Vec<_> = (0..len)
                        .map(|i| Complex64::new((i % 97) as f64 / 43., -0.))
                        .collect();
                    let mut expected = values.clone();
                    for stride in [1, TILE, len / 2] {
                        let rotate = |_: usize, lo: &mut [Complex64], hi: &mut [Complex64]| {
                            for (a, b) in lo.iter_mut().zip(hi) {
                                (*a, *b) = (*a * 0.6 - *b * 0.8, *a * 0.8 + *b * 0.6);
                            }
                        };
                        for pair in expected.chunks_exact_mut(stride * 2) {
                            let (lo, hi) = pair.split_at_mut(stride);
                            rotate(0, lo, hi);
                        }
                        let got = update_pairs(&mut values, stride, 1, &mut tiles, false, rotate);
                        let tile_size = tiles.update_tile(len, workers);
                        assert_eq!(tiles.tiles.len(), if fused { len / tile_size } else { 0 });
                        assert_eq!(got.to_bits(), accumulate(0., &expected).to_bits());
                        let bits = |z: &Complex64| (z.re.to_bits(), z.im.to_bits());
                        assert!(values.iter().map(bits).eq(expected.iter().map(bits)));
                    }
                    assert!(!uses_parallel_tiles(len));
                }
            });
        }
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
            let got = pool.install(|| update_pairs(v, stride, 1, &mut hints, false, |_, _, _| {}));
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
                    update_pairs(
                        &mut values,
                        stride,
                        1,
                        &mut GateTiles::default(),
                        false,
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
        let check = |values: &mut [Complex64]| {
            let expected = accumulate(0.0, values);
            let got = ordered_sum(values);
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
        check(&mut values);
        let mut rng = 317u64;
        for z in &mut values {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            let r = (rng >> 11) as f64 / (1u64 << 53) as f64;
            *z = Complex64::new(r * 1e-4, (r - 0.3) * 1e-3);
        }
        check(&mut values);
        values[..256].fill(Complex64::new(2.0f64.powi(-534), 0.0));
        check(&mut values);
        values[513].re = f64::MAX;
        check(&mut values);
        values[769].im = f64::NAN;
        check(&mut values);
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
        let check = |values: &mut [Complex64]| {
            let expected = accumulate(0.0, values);
            for actual in [ordered_sum(values), pool.install(|| sum(values))] {
                if expected.is_nan() {
                    assert!(actual.is_nan());
                } else {
                    assert_eq!(actual.to_bits(), expected.to_bits());
                }
            }
        };
        check(&mut values);
        values.fill(Complex64::ZERO);
        check(&mut values);
        values[8 * TILE].re = f64::MAX;
        check(&mut values);
        values[9 * TILE].im = f64::NAN;
        check(&mut values);
    }

    #[test]
    fn real_tiles_match_ordered_fold_and_preserve_signed_values() {
        for t in [1, 2, 4, 8] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(t)
                .build()
                .unwrap()
                .install(|| {
                    let mut cache = GateTiles::default();
                    // Switch representations with identical cache length and stale hints.
                    let mut previous = vec![Complex64::new(1e-6, -0.125); 1 << 16];
                    update_pairs(&mut previous, 1, 1, &mut cache, false, |_, _, _| {});
                    let mut values = vec![-0.0f64; 1 << 16];
                    for (i, v) in values.iter_mut().enumerate().skip(2048) {
                        *v = match i % 8192 {
                            0..=1023 => -0.,
                            1024..=2047 => f64::from_bits(1),
                            2048..=3071 => 2f64.powi(-537),
                            3072 => 1.,
                            3073..=4095 => 2f64.powi(-26),
                            _ => (i % 23) as f64 / 817.,
                        };
                    }
                    let mut baseline = values.clone();
                    for stride in [1, 4096, 1024, 1 << 15] {
                        let got =
                            update_pairs(&mut values, stride, 1, &mut cache, false, |_, lo, hi| {
                                lo.swap_with_slice(hi)
                            });
                        for chunk in baseline.chunks_exact_mut(2 * stride) {
                            let (lo, hi) = chunk.split_at_mut(stride);
                            lo.swap_with_slice(hi);
                        }
                        let want = baseline.iter().fold(0.0, |s, x| s + x * x);
                        assert_eq!(got.to_bits(), want.to_bits());
                        assert!(baseline
                            .iter()
                            .zip(&values)
                            .all(|(a, b)| a.to_bits() == b.to_bits()));
                    }
                });
        }
    }

    #[test]
    fn tile_size_tracks_work_per_worker_and_preserves_order_across_resizes() {
        let mut cache = GateTiles {
            capacity: Some(8),
            ..Default::default()
        }; // exercise both policies on smaller CI hosts
        assert_eq!(cache.update_tile(1 << 16, 12), TILE);
        assert_eq!(cache.update_tile(1 << 18, 16), TILE);
        // The first two configurations share a tile count but differ in tile
        // size. Stale prefixes and a later cache resize must both be safe.
        for (width, workers, tile) in [
            (16, 4, 512),
            (17, 4, 1024),
            (17, 8, 512),
            (17, 7, 1024),
            (16, 3, 1024),
            (16, 6, 512),
            (18, 8, 1024),
        ] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            pool.install(|| {
                let mut values: Vec<_> = (0..1 << width)
                    .map(|i| {
                        let re = match i % 4096 {
                            0..=1023 => -0.0,
                            1024..=2047 => 2f64.powi(-537),
                            2048 => 1.0,
                            _ => (i % 13) as f64 / 127.,
                        };
                        Complex64::new(re, if i & 7 == 0 { re } else { -0. })
                    })
                    .collect();
                let mut reference = values.clone();
                for (stride, min_span) in [
                    (1, 1),
                    (256, 1),
                    (512, 512),
                    (1024, 1),
                    (2048, 2048),
                    (1 << (width - 1), 4096),
                ] {
                    let swap = |base: usize, lo: &mut [Complex64], hi: &mut [Complex64]| {
                        assert_eq!(base % min_span, 0);
                        assert!(lo.len() >= min_span);
                        for (i, (a, b)) in lo.iter_mut().zip(hi).enumerate() {
                            if (base + i) & (1 << (width - 2)) != 0 {
                                std::mem::swap(a, b);
                            }
                        }
                    };
                    for (i, chunk) in reference.chunks_exact_mut(2 * stride).enumerate() {
                        let (lo, hi) = chunk.split_at_mut(stride);
                        swap(i * 2 * stride, lo, hi);
                    }
                    let result =
                        update_pairs(&mut values, stride, min_span, &mut cache, false, swap);
                    assert_eq!(cache.tiles.len(), values.len() / tile);
                    assert_eq!(result.to_bits(), accumulate(0., &reference).to_bits());
                    let bits = |x: &Complex64| (x.re.to_bits(), x.im.to_bits());
                    assert!(values.iter().map(bits).eq(reference.iter().map(bits)));
                }
            });
        }
    }
}
