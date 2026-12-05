use super::{reserve_group, Factor, FactorState, GroupedState, Wire};
use num_complex::Complex64;
use smallvec::SmallVec;

impl GroupedState {
    pub(super) fn split_singletons(
        &mut self,
        index: usize,
        mut pivot: Option<usize>,
    ) -> Result<(), String> {
        let mut maps = (None, None);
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
            match factor.split_singleton(pivot.take(), self.next_order, tight, &mut maps)? {
                Some(single) => {
                    #[cfg(not(target_arch = "wasm32"))]
                    {
                        self.widest_split = self.widest_split.max(factor.wires.len() + 1);
                    }

                    if let (Some(budget), Some(before)) = (&mut self.dense_budget, before) {
                        let after = factor.state.dense_bytes();
                        if !tight && after != 0 {
                            budget.fresh(std::mem::size_of_val(factor.amplitudes()) as u64, true);
                        }
                        budget.live = budget.live - before + after;
                    }
                    self.wire_locations[single.wires[0] as usize] = self.factors.len() as u32;
                    self.next_order += 1;
                    self.factors.push(single);
                    let remaining = &self.factors[index];
                    // A split changes both indices and rounded values. Probe
                    // the new factor before searching for a second pivot.
                    if !super::needs_split_check(remaining.amplitudes(), remaining.wires.len(), 1.)
                    {
                        break;
                    }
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
        maps: &mut SplitMaps,
    ) -> Result<Option<Factor>, String> {
        let FactorState::Group(values) = &mut self.state else {
            return Ok(None);
        };
        // Each wire defines a 2 x N matrix, with one row for each bit value.
        // A largest-amplitude pivot lies in a nonzero row and bounds the
        // magnitude of the other row's candidate multiplier by one.
        let (occupied, transfer) = if maps.0.is_some() {
            *maps
        } else if in_place {
            Occupied::probe_maps::<true>(values)
        } else {
            (Occupied::probe(values), None)
        };
        let pivot = pivot.unwrap_or_else(|| {
            occupied.map_or_else(|| largest_amplitude(values), |m| m.pivot(values))
        });
        let mut failed_address = None;
        for bit in 0..self.wires.len() {
            let mask = 1 << bit;
            let pivot_bit = pivot & mask;
            let ratio = values[pivot ^ mask] / values[pivot];
            if let Some(address) =
                mismatch(values, mask, pivot_bit, ratio, occupied, failed_address)
            {
                failed_address = Some(address);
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
                compact_row(values, mask, pivot_bit, scale, transfer);
            } else if self.wires.len() == 2 {
                let mut rest =
                    row_indices(values.len(), mask, pivot_bit).map(|i| values[i] * scale);
                self.state = FactorState::Single(Wire::from_factor([
                    rest.next().expect("two-entry row"),
                    rest.next().expect("two-entry row"),
                ]));
            } else {
                let (_, mut remainder) = reserve_group(self.wires.len() - 1)?;
                append_row(values, mask, pivot_bit, scale, &mut remainder);
                self.state = FactorState::Group(remainder);
            }
            *maps = project_maps((occupied, transfer), mask, pivot_bit, scale);
            return Ok(Some(Factor {
                order,
                wires: SmallVec::from_buf([self.wires.remove(bit)]),
                state: FactorState::Single(Wire::from_factor(pair)),
            }));
        }
        Ok(None)
    }
}

// Insert the selected wire bit into each compressed column address.
fn row_index(i: usize, mask: usize, side: usize) -> usize {
    let low = i & (mask - 1);
    ((i - low) << 1) | side | low
}
fn row_indices(len: usize, mask: usize, side: usize) -> impl Iterator<Item = usize> {
    (0..len / 2).map(move |i| row_index(i, mask, side))
}

// Append the pivot row in address order. The lowest bit selects alternating
// entries. Higher bits select contiguous runs from each pair of runs.
fn append_row(
    values: &[Complex64],
    mask: usize,
    side: usize,
    scale: f64,
    out: &mut Vec<Complex64>,
) {
    #[cfg(not(target_arch = "wasm32"))]
    if super::ordered_norm::uses_parallel_tiles(values.len()) {
        use rayon::prelude::*;
        out.par_extend(
            (0..values.len() / 2)
                .into_par_iter()
                .map(|i| values[row_index(i, mask, side)] * scale),
        );
        return;
    }
    if mask == 1 {
        let side = side & 1;
        out.extend(values.as_chunks::<2>().0.iter().map(|v| v[side] * scale));
    } else if mask < 8 {
        out.extend(row_indices(values.len(), mask, side).map(|i| values[i] * scale));
    } else {
        for chunk in values.chunks_exact(2 * mask) {
            let run = &chunk[side..side + mask];
            if scale == 1.0 {
                out.extend_from_slice(run);
            } else {
                out.extend(run.iter().map(|&z| z * scale));
            }
        }
    }
}

// The split check ignores signs of zero. Compaction must preserve them,
// so a clear bit here certifies a block of positive complex zeros only.
#[derive(Clone, Copy)]
struct TransferMap(u64);

// Retain capacity under a tight budget. Walk destinations in ascending
// order so no write can affect a future source (row_index(i) >= i).
fn compact_row(
    values: &mut Vec<Complex64>,
    mask: usize,
    side: usize,
    scale: f64,
    transfer: Option<TransferMap>,
) {
    compact_prefix(values, mask, side, scale, transfer);
    values.truncate(values.len() / 2);
}

fn compact_prefix(
    values: &mut [Complex64],
    mask: usize,
    side: usize,
    scale: f64,
    transfer: Option<TransferMap>,
) {
    let half = values.len() / 2;
    let transfer = transfer.filter(|_| scale.is_finite() && scale > 0.);
    #[cfg(not(target_arch = "wasm32"))]
    if transfer.is_none() && super::ordered_norm::uses_parallel_tiles(half) {
        use rayon::prelude::*;
        let (lower, upper) = values.split_at_mut(half);
        let (dest, side) = if mask < half {
            // Finish all reads from the lower half before overwriting
            // its second quarter. The removed bit lies below the half
            // boundary, so its position is unchanged in the upper half.
            compact_prefix(lower, mask, side, scale, None);
            (&mut lower[half / 2..], side)
        } else if side == 0 {
            if scale != 1.0 {
                lower.par_iter_mut().for_each(|z| *z *= scale);
            }
            return;
        } else {
            (lower, 0)
        };
        dest.par_iter_mut().enumerate().for_each(|(i, z)| {
            *z = upper[row_index(i, mask, side)] * scale;
        });
        return;
    }
    let width = transfer.map_or(half, |_| values.len() / 64);
    for start in (0..half).step_by(width) {
        let end = start + width;
        if let Some(TransferMap(bits)) = transfer {
            // For a removed bit below the block width, these two endpoints
            // lie in adjacent blocks. For a higher bit the whole source
            // is one aligned block. The endpoints cover all possible reads.
            let first = row_index(start, mask, side) / width;
            let last = row_index(end - 1, mask, side) / width;
            if bits & ((1 << first) | (1 << last)) == 0 {
                if bits & (1 << (start / width)) != 0 {
                    values[start..end].fill(Complex64::ZERO);
                }
                continue;
            }
        }
        if mask == 1 {
            for i in start..end {
                values[i] = values[2 * i + side] * scale;
            }
        } else if mask >= 8 && scale == 1.0 {
            let run = width.min(mask);
            for dest in (start..end).step_by(run) {
                let src = row_index(dest, mask, side);
                if src != dest {
                    values.copy_within(src..src + run, dest);
                }
            }
        } else {
            for i in start..end {
                values[i] = values[row_index(i, mask, side)] * scale;
            }
        }
    }
}

// Return an address in a column that fails the original exact test. Recheck
// the previous counterexample with this wire's own ratio and orientation.
fn mismatch(
    values: &[Complex64],
    mask: usize,
    side: usize,
    ratio: Complex64,
    occupied: Option<Occupied>,
    previous: Option<usize>,
) -> Option<usize> {
    let project = |i: usize| (i & !mask) | side;
    let differs = |&i: &usize| values[i] * ratio != values[i ^ mask];
    if let Some(i) = previous {
        if differs(&project(i)) {
            return Some(i);
        }
    }
    // With a finite multiplier two zeros always match, including signed zeros.
    // A column with either entry nonzero is covered by projecting both rows.
    let i = if let Some(m) = occupied.filter(|_| ratio.re.is_finite() && ratio.im.is_finite()) {
        m.ranges().find_map(|r| r.map(project).find(differs))
    } else if values.len() >= 1 << super::MIN_PROBE_WIRES {
        dense_mismatch(values, mask, side, ratio)
    } else {
        row_indices(values.len(), mask, side).find(differs)
    }?;
    Some(if values[i ^ mask] != Complex64::ZERO {
        i ^ mask
    } else {
        i
    })
}

// Reject early before dispatching a longer scan. The block scan still
// compares every rounded product exactly and returns the first mismatch.
fn dense_mismatch(
    values: &[Complex64],
    mask: usize,
    side: usize,
    ratio: Complex64,
) -> Option<usize> {
    const BLOCK: usize = 8;
    let scalar = |j| {
        (j..j + BLOCK)
            .map(|i| row_index(i, mask, side))
            .find(|&i| values[i] * ratio != values[i ^ mask])
    };
    if let Some(i) = scalar(0) {
        return Some(i);
    }
    // M is the contiguous run length, capped at BLOCK. For a low wire
    // each run skips M entries of the opposite row. For higher wires the
    // block is contiguous. All starts align to BLOCK logical columns.
    fn blocks<const M: usize>(
        values: &[Complex64],
        mask: usize,
        side: usize,
        ratio: Complex64,
        lo: usize,
        hi: usize,
    ) -> Option<usize> {
        for j in (lo..hi).step_by(BLOCK) {
            let i = row_index(j, mask, side);
            let k = i ^ mask;
            let span = 2 * BLOCK - M;
            let a = &values[i..i + span];
            let b = &values[k..k + span];
            let mut differs = false;
            for lane in 0..BLOCK {
                let p = lane + (lane & !(M - 1));
                let z = a[p] * ratio;
                differs |= (z.re != b[p].re) | (z.im != b[p].im);
            }
            if differs {
                return Some(j);
            }
        }
        None
    }
    let check = |lo, hi| match mask {
        1 => blocks::<1>(values, mask, side, ratio, lo, hi),
        2 => blocks::<2>(values, mask, side, ratio, lo, hi),
        4 => blocks::<4>(values, mask, side, ratio, lo, hi),
        _ => blocks::<BLOCK>(values, mask, side, ratio, lo, hi),
    };
    let end = values.len() / 2;
    #[cfg(not(target_arch = "wasm32"))]
    if values.len() >= super::schedule::PARALLEL_MIN
        && super::schedule::parallel_update(values.len())
    {
        use rayon::prelude::*;
        const COLUMNS: usize = 8192;
        let block = (0..end / COLUMNS)
            .into_par_iter()
            .find_map_first(|t| check((t * COLUMNS).max(BLOCK), (t + 1) * COLUMNS))?;
        return scalar(block);
    }
    scalar(check(BLOCK, end)?)
}

// Cover all occupied addresses with at most 64 equal blocks. Stop probing
// dense factors early. A missing bitmap always retains the complete scan.
#[derive(Clone, Copy)]
struct Occupied {
    bits: u64,
    len: usize,
}

// These maps live only for the consecutive splits following one gate.
// They may include empty blocks, but must cover all possible nonzeros.
type SplitMaps = (Option<Occupied>, Option<TransferMap>);

fn project_maps(maps: SplitMaps, mask: usize, side: usize, scale: f64) -> SplitMaps {
    let (Some(occupied), transfer) = maps else {
        return (None, None);
    };
    // Keep at least eight entries per block and require positive zeros
    // to remain positive zeros when the selected row is scaled.
    let len = occupied.len / 2;
    if len < 8 || !scale.is_finite() || scale <= 0. {
        return (None, None);
    }
    let project = |bits: u64| {
        if mask < occupied.len {
            // Each old block contributes its selected half in place.
            return bits;
        }
        // The bit selects whole old blocks. Each selected block covers
        // two adjacent new blocks because the block length has halved.
        let mask = mask / occupied.len;
        let side = side / occupied.len;
        let mut out = 0u64;
        for i in 0..32 {
            if bits & (1 << row_index(i, mask, side)) != 0 {
                out |= 3 << (2 * i);
            }
        }
        out
    };
    let bits = project(occupied.bits);
    if bits.count_ones() > 16 {
        return (None, None);
    }
    let transfer = transfer
        .map(|m| TransferMap(project(m.0)))
        .filter(|m| m.0.count_ones() <= 16);
    (Some(Occupied { bits, len }), transfer)
}

impl Occupied {
    fn probe(values: &[Complex64]) -> Option<Self> {
        Self::probe_maps::<false>(values).0
    }
    fn probe_maps<const TRACK_TRANSFER: bool>(
        values: &[Complex64],
    ) -> (Option<Self>, Option<TransferMap>) {
        if values.len() < 512 {
            return (None, None);
        }
        debug_assert!(values.len().is_power_of_two());
        let len = values.len() / 64;
        let classify = |i: usize, block: &[Complex64]| {
            let mut copy = 0;
            for lane in block.as_chunks::<8>().0 {
                let raw = lane
                    .iter()
                    .fold(0u64, |m, z| m | z.re.to_bits() | z.im.to_bits());
                // Ignore signs for the numeric test and keep subnormals.
                if raw << 1 != 0 {
                    return (1u64 << i, 1u64 << i);
                }
                if TRACK_TRANSFER {
                    copy |= raw;
                }
            }
            (0, u64::from(copy != 0) << i)
        };
        let (mut bits, mut copy_bits) = (0, 0);
        for (i, block) in values.chunks_exact(len).enumerate() {
            let (nonzero, dirty) = classify(i, block);
            copy_bits |= dirty;
            if nonzero != 0 {
                bits |= nonzero;
                if bits.count_ones() > 16 {
                    return (None, None);
                }
                continue;
            }
            // A full empty block required a scan. Share the remaining
            // blocks on large factors. Dense prefixes keep the early exit.
            #[cfg(not(target_arch = "wasm32"))]
            if super::ordered_norm::uses_parallel_tiles(values.len()) {
                use rayon::prelude::*;
                let start = i + 1;
                let (rest, dirty) = values[start * len..]
                    .par_chunks_exact(len)
                    .enumerate()
                    .map(|(j, block)| classify(start + j, block))
                    .reduce(|| (0, 0), |a, b| (a.0 | b.0, a.1 | b.1));
                bits |= rest;
                copy_bits |= dirty;
                break;
            }
        }
        (
            (bits.count_ones() <= 16).then_some(Self { bits, len }),
            (TRACK_TRANSFER && copy_bits.count_ones() <= 16).then_some(TransferMap(copy_bits)),
        )
    }
    fn ranges(mut self) -> impl Iterator<Item = std::ops::Range<usize>> {
        std::iter::from_fn(move || {
            if self.bits == 0 {
                return None;
            }
            let i = self.bits.trailing_zeros() as usize;
            self.bits &= self.bits - 1;
            Some(i * self.len..(i + 1) * self.len)
        })
    }
    fn pivot(self, values: &[Complex64]) -> usize {
        // Even if all squared magnitudes underflow, the last index wins.
        let mut score = 0.;
        let mut index = values.len() - 1;
        for r in self.ranges() {
            let start = r.start;
            let (offset, v) = maximum(values[r].as_chunks::<LANES>().0.iter());
            if v > 0. && v >= score {
                score = v;
                index = start + offset;
            }
        }
        index
    }
}

// A rounded proportional row has only small two-column minors. The threshold
// covers the two row products, both cross products and the subtraction, in
// either row orientation. See the derivation in the benchmark notes.
pub(super) fn contradicts_product(a: Complex64, b: Complex64, c: Complex64, d: Complex64) -> bool {
    fn size(z: Complex64) -> f64 {
        z.re.abs() + z.im.abs() + 1e-150
    }
    let bound = (size(a) * size(d) + size(b) * size(c)) * 1e-12;
    let diff = a * d - b * c;
    diff.re.abs() + diff.im.abs() > bound
}

pub(super) fn all_wires_resist_split(values: &[Complex64], width: usize, norm: f64) -> bool {
    probe_rows(values.len(), width, |i| values[i] / norm)
}

pub(super) fn probe_rows(len: usize, width: usize, get: impl Fn(usize) -> Complex64) -> bool {
    let last = len - 1;
    let first = get(0);
    (0..width).all(|bit| {
        let mask = 1 << bit;
        let (mut a, mut b) = (first, get(mask));
        // Probe the far end, alternating bits and a spread of other columns.
        // An empty column cannot witness a minor. Replace it when possible.
        let probes = || {
            [last, last / 3, 2 * (last / 3), 3, 15, 63]
                .into_iter()
                .chain((1usize..=8).map(|j| j.wrapping_mul(0x9e3779b9) & last))
                .map(|i| (get((i & last) & !mask), get((i & last) | mask)))
        };
        probes().any(|(c, d)| {
            if a == Complex64::ZERO && b == Complex64::ZERO {
                (a, b) = (c, d);
                false
            } else {
                contradicts_product(a, b, c, d)
            }
        }) || super::real_rows::incompatible(a, b, probes())
    })
}

// Search four interleaved sequences independently, then select the largest
// (score, index). Last index wins every tie, including across lanes and tiles.
// Each joined factor has a power-of-two length of at least four.
const LANES: usize = 4;

fn maximum<'a>(blocks: impl Iterator<Item = &'a [Complex64; LANES]>) -> (usize, f64) {
    let mut indices = [0; LANES];
    let mut scores = [-1.; LANES];
    for (i, block) in blocks.enumerate() {
        for j in 0..LANES {
            let score = block[j].norm_sqr();
            if score >= scores[j] {
                scores[j] = score;
                indices[j] = i * LANES + j;
            }
        }
    }
    indices
        .into_iter()
        .zip(scores)
        .max_by(|(i, a), (j, b)| a.total_cmp(b).then(i.cmp(j)))
        .unwrap()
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
    debug_assert_eq!(values.len() % LANES, 0);
    tile_pivot(values.par_chunks_mut(TILE).map(|chunk| {
        maximum(chunk.as_chunks_mut::<LANES>().0.iter_mut().map(|block| {
            for value in block.iter_mut() {
                *value /= norm;
            }
            &*block
        }))
    }))
}

fn largest_amplitude(values: &[Complex64]) -> usize {
    debug_assert_eq!(values.len() % LANES, 0);
    let contiguous_maximum = |chunk: &[Complex64]| maximum(chunk.as_chunks::<LANES>().0.iter());
    #[cfg(not(target_arch = "wasm32"))]
    if values.len() >= 1 << super::DENSE_FACTOR_WIRES {
        use rayon::prelude::*;
        return tile_pivot(values.par_chunks(TILE).map(contiguous_maximum));
    }
    contiguous_maximum(values).0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn projected_blocks_cover_rounded_rows_and_signed_zeros() {
        for width in [10, 13, 16] {
            let n = 1 << width;
            let block = n / 64;
            let mut source = vec![Complex64::ZERO; n];
            for i in [0, 1, 7, 31, 32, 63] {
                source[i * block..(i + 1) * block].copy_from_slice(&transfer_fixture(block));
            }
            source[22 * block].im = -0.0;
            source[41 * block + 1].re = f64::from_bits(1);
            let maps = Occupied::probe_maps::<true>(&source);
            for bit in 0..width {
                let mask = 1 << bit;
                for side in [0, mask] {
                    for scale in [1., 2.0_f64.sqrt()] {
                        let row: Vec<_> = row_indices(n, mask, side)
                            .map(|i| source[i] * scale)
                            .collect();
                        let (numeric, transfer) = project_maps(maps, mask, side, scale);
                        let numeric = numeric.unwrap();
                        let transfer = transfer.unwrap();
                        assert_eq!(numeric.len * 64, row.len());
                        for (i, z) in row.iter().enumerate() {
                            let flag = 1 << (i / numeric.len);
                            if *z != Complex64::ZERO {
                                assert_ne!(numeric.bits & flag, 0);
                            }
                            if z.re.to_bits() | z.im.to_bits() != 0 {
                                assert_ne!(transfer.0 & flag, 0);
                            }
                        }
                        let pivot = numeric.pivot(&row);
                        assert_eq!(pivot, largest_amplitude(&row));
                        for k in 0..width - 1 {
                            let m = 1 << k;
                            let ratio = row[pivot ^ m] / row[pivot];
                            let test =
                                |map| mismatch(&row, m, pivot & m, ratio, map, None).is_none();
                            assert_eq!(test(Some(numeric)), test(None));
                        }
                        let m = 1 << (bit % (width - 1));
                        let expect: Vec<_> = row_indices(row.len(), m, pivot & m)
                            .map(|i| row[i] * scale)
                            .collect();
                        let mut actual = row;
                        compact_row(&mut actual, m, pivot & m, scale, Some(transfer));
                        assert_bits(&actual, &expect);
                    }
                }
            }
        }
    }

    #[test]
    fn projection_falls_back_for_small_dense_or_invalid_rows() {
        let map = |bits, len| (Some(Occupied { bits, len }), Some(TransferMap(bits)));
        for (maps, scale) in [
            ((None, None), 1.),
            (map(1, 8), 1.),
            (map(0x1ff, 16), 1.),
            (map(1, 16), f64::NAN),
            (map(1, 16), f64::INFINITY),
            (map(1, 16), -0.),
            (map(1, 16), -1.),
        ] {
            assert!(matches!(project_maps(maps, 512, 0, scale), (None, None)));
        }
        let (numeric, transfer) = project_maps((map(1, 16).0, map(0x1ff, 16).1), 512, 0, 1.);
        assert_eq!(numeric.unwrap().bits, 3);
        assert!(transfer.is_none());
    }

    fn transfer_fixture(n: usize) -> Vec<Complex64> {
        let scalars = [
            0.0,
            -0.0,
            f64::from_bits(1),
            -f64::from_bits(1),
            0.3,
            -0.4,
            f64::MIN_POSITIVE,
        ];
        (0..n)
            .map(|i| Complex64::new(scalars[i % 7], scalars[(i / 7 + 4) % 7]))
            .collect()
    }

    fn assert_bits(a: &[Complex64], b: &[Complex64]) {
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(b) {
            assert_eq!(
                (x.re.to_bits(), x.im.to_bits()),
                (y.re.to_bits(), y.im.to_bits())
            );
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn disjoint_compaction_matches_ordered_filter_and_preserves_capacity() {
        // The largest length needs two successive parallel transfers. Test
        // removed bits both inside and at the boundaries of those halves.
        for threads in [3, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    for width in [18, 19, 20] {
                        let v = transfer_fixture(1 << width);
                        let mut dst = Vec::with_capacity(v.len() + 8);
                        let (ptr, cap) = (dst.as_ptr(), dst.capacity());
                        for bit in [0, 1, 3, 9, width - 3, width - 2, width - 1] {
                            let mask = 1 << bit;
                            for side in [0, mask] {
                                for scale in [1., 2.0f64.sqrt()] {
                                    dst.clear();
                                    dst.extend_from_slice(&v);
                                    compact_row(&mut dst, mask, side, scale, None);
                                    assert_eq!(dst.len(), v.len() / 2);
                                    assert_eq!((dst.as_ptr(), dst.capacity()), (ptr, cap));
                                    let row =
                                        v.iter().enumerate().filter(|(i, _)| i & mask == side);
                                    for (&actual, (_, &original)) in dst.iter().zip(row) {
                                        let expected = original * scale;
                                        assert_eq!(
                                            (actual.re.to_bits(), actual.im.to_bits()),
                                            (expected.re.to_bits(), expected.im.to_bits())
                                        );
                                    }
                                }
                            }
                        }
                    }
                });
        }
    }

    #[test]
    fn transfer_map_distinguishes_signed_zeros_without_changing_numeric_coverage() {
        let mut v = vec![Complex64::ZERO; 512];
        v[511] = Complex64::new(0., -f64::from_bits(1));
        for i in 0..16 {
            let (numeric, transfer) = Occupied::probe_maps::<true>(&v);
            assert_eq!(numeric.unwrap().bits, 1 << 63);
            assert_eq!(transfer.unwrap().0, (1 << 63) | ((1 << i) - 1));
            v[8 * i + 7] = Complex64::new(-0., -0.);
        }
        let (numeric, transfer) = Occupied::probe_maps::<true>(&v);
        assert_eq!(numeric.unwrap().bits, 1 << 63);
        assert!(transfer.is_none());
        assert!(Occupied::probe_maps::<true>(&v[..256]).1.is_none());
    }

    fn check_sparse_transfer(n: usize, bits: impl Iterator<Item = usize>) {
        let width = n / 64;
        let mut v = vec![Complex64::ZERO; n];
        let active = [0, 2, 3, 7, 15, 28, 29, 31, 32, 33, 48, 57, 63];
        for (j, block) in active.iter().enumerate() {
            for k in [0, width / 2, width - 1] {
                v[block * width + k] = match (j + k) % 4 {
                    0 => Complex64::new(0., -0.),
                    1 => Complex64::new(-0., -0.),
                    2 => Complex64::new(f64::from_bits(1), -f64::MIN_POSITIVE),
                    _ => Complex64::new(-0.7, 0.02),
                };
            }
        }
        let (numeric, transfer) = Occupied::probe_maps::<true>(&v);
        assert_eq!(numeric.unwrap().bits, Occupied::probe(&v).unwrap().bits);
        assert_eq!(
            transfer.unwrap().0,
            active.iter().fold(0, |m, &i| m | (1 << i))
        );
        for bit in bits {
            let mask = 1 << bit;
            for side in [0, mask] {
                for scale in [1., 1.0f64.next_up(), 2.0f64.sqrt(), -1.] {
                    let expected: Vec<_> = v
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| i & mask == side)
                        .map(|(_, z)| *z * scale)
                        .collect();
                    let mut dst = v.clone();
                    let (ptr, cap) = (dst.as_ptr(), dst.capacity());
                    compact_row(&mut dst, mask, side, scale, transfer);
                    assert_bits(&dst, &expected);
                    assert_eq!((dst.as_ptr(), dst.capacity()), (ptr, cap));
                }
            }
        }
    }

    #[test]
    fn sparse_transfer_preserves_bits_for_every_wire_and_orientation() {
        for n in [9, 12, 14] {
            check_sparse_transfer(1 << n, 0..n);
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn parallel_scan_and_sparse_transfer_match_scalar_at_block_boundary() {
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap()
            .install(|| {
                check_sparse_transfer(1 << 18, [0, 3, 11, 12, 13, 17].into_iter());
            });
    }

    #[test]
    fn transfers_preserve_every_row_bit_and_capacity() {
        let v = transfer_fixture(4096);
        for bit in 0..12 {
            let mask = 1 << bit;
            for side in [0, mask] {
                for scale in [1., 1.0f64.next_up(), 2.0f64.sqrt()] {
                    let expected: Vec<_> = v
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| i & mask == side)
                        .map(|(_, z)| *z * scale)
                        .collect();
                    let mut out = Vec::with_capacity(expected.len());
                    let ptr = out.as_ptr();
                    append_row(&v, mask, side, scale, &mut out);
                    assert_bits(&out, &expected);
                    assert_eq!(out.as_ptr(), ptr);
                    let mut compact = v.clone();
                    let ptr = compact.as_ptr();
                    let cap = compact.capacity();
                    compact_row(&mut compact, mask, side, scale, None);
                    assert_bits(&compact, &expected);
                    assert_eq!(compact.as_ptr(), ptr);
                    assert_eq!(compact.capacity(), cap);
                }
            }
        }
    }

    #[test]
    fn direct_tensor_matches_ordered_product_in_reserved_buffer() {
        let data = transfer_fixture(256);
        for (h, l) in [(2, 2), (128, 2), (2, 128), (4, 8), (64, 64)] {
            for start in 0..49 {
                let low = &data[start..start + l];
                let high = &data[..h];
                let mut expected = vec![Complex64::ONE; l * h];
                for (i, z) in expected.iter_mut().enumerate() {
                    *z *= low[i % l];
                }
                for (i, z) in expected.iter_mut().enumerate() {
                    *z *= high[i / l];
                }
                let mut out = Vec::with_capacity(l * h);
                let ptr = out.as_ptr();
                super::super::append_tensor(low, high, &mut out);
                assert_eq!(out.as_ptr(), ptr);
                assert_bits(&out, &expected);
            }
        }
    }

    fn check_dense_row(len: usize, masks: &[usize], positions: &[usize]) {
        let ratio = Complex64::new(-0.25, 0.5);
        let mut values = transfer_fixture(len);
        for &mask in masks {
            for side in [0, mask] {
                let indices: Vec<_> = row_indices(len, mask, side).collect();
                for &i in &indices {
                    values[i ^ mask] = values[i] * ratio;
                }
                assert_eq!(dense_mismatch(&values, mask, side, ratio), None);
                for &pos in positions {
                    let i = indices[pos];
                    let saved = values[i ^ mask];
                    values[i ^ mask].im = saved.im.next_up();
                    assert_eq!(dense_mismatch(&values, mask, side, ratio), Some(i));
                    values[i ^ mask] = saved;
                }
                // Multiple counterexamples must retain the first address.
                for pos in [len / 2 - 1, len / 4, 9] {
                    values[indices[pos] ^ mask] = Complex64::new(f64::NAN, 0.);
                }
                assert_eq!(dense_mismatch(&values, mask, side, ratio), Some(indices[9]));
                for pos in [len / 2 - 1, len / 4, 9] {
                    let i = indices[pos];
                    values[i ^ mask] = values[i] * ratio;
                }
            }
        }
    }

    #[test]
    fn dense_check_matches_the_scalar_first_mismatch_at_every_position() {
        check_dense_row(
            512,
            &[1, 2, 4, 8, 16, 32, 64, 128, 256],
            &(0..256).collect::<Vec<_>>(),
        );
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn dense_checks_keep_first_mismatch_across_worker_tiles() {
        for threads in [1, 2, 4] {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| {
                    check_dense_row(
                        1 << 18,
                        &[1, 8, 1 << 17],
                        &[0, 7, 8, 8191, 8192, 8193, 65536, 131071],
                    );
                });
        }
    }

    #[test]
    fn occupied_blocks_cover_subnormals_and_preserve_last_maximum() {
        let mut v = vec![Complex64::new(-0., 0.); 4096];
        assert_eq!(Occupied::probe(&v).unwrap().bits, 0);
        for i in [63, 64, 4095] {
            v[i] = Complex64::new(0., -f64::from_bits(1));
        }
        let m = Occupied::probe(&v).unwrap();
        assert_eq!(m.bits, 3 | (1 << 63));
        assert_eq!(m.pivot(&v), largest_amplitude(&v));
        for i in [61, 63, 65, 4091] {
            v[i] = Complex64::new(0., -0.8);
        }
        assert_eq!(m.pivot(&v), 4091);
        for j in 0..15 {
            v[j * 64] = Complex64::new(1., 0.);
        }
        assert_eq!(Occupied::probe(&v).unwrap().bits.count_ones(), 16);
        v[15 * 64] = Complex64::new(0., f64::from_bits(1));
        assert!(Occupied::probe(&v).is_none());
        assert!(Occupied::probe(&v[..256]).is_none());
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn large_occupancy_map_preserves_prefix_and_last_block() {
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap()
            .install(|| {
                let n = 1 << 18;
                let mut v = vec![Complex64::new(-0., 0.); n];
                assert_eq!(Occupied::probe(&v).unwrap().bits, 0);
                let tiny = Complex64::new(-f64::from_bits(1), -0.);
                v[n - 1] = tiny;
                let mut expected = 1 << 63;
                for bit in 0..15 {
                    v[(bit + 1) * (n / 64) - 1] = tiny;
                    expected |= 1 << bit;
                    assert_eq!(Occupied::probe(&v).unwrap().bits, expected);
                }
                v[n / 2] = tiny;
                assert!(Occupied::probe(&v).is_none());
                v.fill(tiny);
                assert!(Occupied::probe(&v).is_none());
            });
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn large_transfers_keep_reserved_storage_and_ordered_bits() {
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap()
            .install(|| {
                let n = 1 << 18;
                let high = transfer_fixture(n / 2);
                let low = [
                    Complex64::new(-0., -0.),
                    Complex64::new(-0.4, f64::from_bits(1)),
                ];
                let expected: Vec<_> = (0..n)
                    .map(|i| (Complex64::ONE * low[i % 2]) * high[i / 2])
                    .collect();
                let mut out = Vec::with_capacity(n);
                let ptr = out.as_ptr();
                super::super::append_tensor(&low, &high, &mut out);
                assert_bits(&out, &expected);
                assert_eq!(ptr, out.as_ptr());
                let values = transfer_fixture(n);
                for bit in [0, 1, 2, 3, 9, 17] {
                    let mask = 1 << bit;
                    for side in [0, mask] {
                        for scale in [1., 1.0f64.next_up(), 2.0f64.sqrt()] {
                            let expected: Vec<_> = values
                                .iter()
                                .enumerate()
                                .filter(|(i, _)| i & mask == side)
                                .map(|(_, z)| *z * scale)
                                .collect();
                            out.clear();
                            append_row(&values, mask, side, scale, &mut out);
                            assert_bits(&out, &expected);
                            assert_eq!(ptr, out.as_ptr());
                        }
                    }
                }
            });
    }

    #[test]
    fn sparse_rows_match_full_check_for_every_wire_and_orientation() {
        // Compare each row decision against the full column traversal.
        let mut rng = 311u64;
        for width in [9u32, 12] {
            let len = 1usize << width;
            for bit in 0..width {
                for flipped in [0, 1usize << bit] {
                    for ratio in [
                        Complex64::ZERO,
                        Complex64::new(0., -0.5),
                        Complex64::new(1., 0.),
                    ] {
                        let mut v = vec![Complex64::new(-0., 0.); len];
                        for k in 0..8 {
                            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                            let i = (((rng >> 32) as usize & (len - 1)) & !(1 << bit)) | flipped;
                            v[i] = if k == 0 {
                                Complex64::new(0., f64::from_bits(1))
                            } else {
                                Complex64::new(k as f64 / 8., 0.)
                            };
                            v[i ^ (1 << bit)] = v[i] * ratio;
                        }
                        let m = Occupied::probe(&v).unwrap();
                        let pivot = largest_amplitude(&v);
                        assert_eq!(m.pivot(&v), pivot);
                        let mut hint = None;
                        for j in 0..width {
                            let mask = 1 << j;
                            let side = pivot & mask;
                            let ratio = v[pivot ^ mask] / v[pivot];
                            let expected = (0..len)
                                .filter(|i| i & mask == side)
                                .any(|i| v[i] * ratio != v[i ^ mask]);
                            for occupied in [None, Some(m)] {
                                let found = mismatch(&v, mask, side, ratio, occupied, hint);
                                assert_eq!(found.is_some(), expected);
                                if let Some(i) = found {
                                    let p = (i & !mask) | side;
                                    assert_ne!(v[p] * ratio, v[p ^ mask]);
                                    hint = Some(i);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn minors_accept_rounded_proportional_columns_in_either_orientation() {
        let mut seed = 311u64;
        let mut sample = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            // Includes subnormal and normal values at a wide range of exponents.
            f64::from_bits(seed)
        };
        let mut checked = 0;
        for _ in 0..100_000 {
            let a = Complex64::new(sample(), sample());
            let c = Complex64::new(sample(), sample());
            let ratio = Complex64::new(sample(), sample());
            let b = a * ratio;
            let d = c * ratio;
            if [a, b, c, d]
                .iter()
                .all(|z| z.re.is_finite() && z.im.is_finite())
            {
                assert!(!contradicts_product(a, b, c, d));
                assert!(!contradicts_product(b, a, d, c));
                checked += 1;
            }
        }
        assert!(checked > 10_000);
        let z = Complex64::from;
        assert!(!contradicts_product(z(1.), z(1.), z(1.), z(1f64.next_up())));
        assert!(contradicts_product(z(1.), z(1.), z(1.), z(-1.)));
        assert!(contradicts_product(z(1.), z(0.), z(0.), z(1.)));
    }

    #[test]
    fn sampled_minors_reject_entangled_wires_and_keep_product_wires() {
        let mut values = vec![Complex64::ZERO; 512];
        values[0] = Complex64::from(1.);
        values[511] = Complex64::from(-1.);
        assert!(all_wires_resist_split(&values, 9, 1.));
        for bit in 0..9 {
            for ratio in [Complex64::ZERO, Complex64::new(-0.123, 0.456)] {
                let mut product: Vec<_> = (0..512)
                    .map(|i| Complex64::new((i % 37) as f64 / 37., (i % 43) as f64 / 43.))
                    .collect();
                for j in 0..512 {
                    if j & (1 << bit) == 0 {
                        product[j | (1 << bit)] = product[j] * ratio;
                    }
                }
                assert!(!all_wires_resist_split(&product, 9, 1.));
            }
        }
        values[0] = Complex64::from(f64::from_bits(1));
        assert!(!all_wires_resist_split(&values, 9, 4.));
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn minor_witness_keeps_every_product_wire() {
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
        assert!(all_wires_resist_split(&values, 5, 1.0));
        for bit in 0..5 {
            for multiplier in multipliers {
                let mut product = values.clone();
                for i in 0..product.len() {
                    if i & (1 << bit) == 0 {
                        product[i | (1 << bit)] = product[i] * multiplier;
                    }
                }
                assert!(!all_wires_resist_split(&product, 5, 1.0));
            }
        }
        for v in &mut values {
            v.re = f64::from_bits(1).copysign(v.re);
            v.im = f64::from_bits(1).copysign(v.im);
        }
        // Both components round to signed zero after division.
        assert!(!all_wires_resist_split(&values, 5, 4.0));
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
