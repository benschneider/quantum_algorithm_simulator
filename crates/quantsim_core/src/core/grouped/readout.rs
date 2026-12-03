use super::{Factor, FactorState, GroupedState};
use crate::{BasisIndex, ScaledAmplitude};
use num_complex::Complex64;
use rand::{rngs::StdRng, Rng, SeedableRng};

const CDF_BLOCK: usize = 4096;

#[derive(Debug, Clone)]
pub(super) struct FactorCheckpoints {
    slot: usize,
    ends: std::sync::OnceLock<Box<[f64]>>,
}

fn block_ends(amplitudes: &[Complex64]) -> Box<[f64]> {
    let mut end = 0.0;
    amplitudes
        .chunks(CDF_BLOCK)
        .map(|chunk| {
            // Carry the rounded sum across block boundaries, including ties.
            for amplitude in chunk {
                end += amplitude.norm_sqr();
            }
            end
        })
        .collect()
}

/// Resolve sorted draws in their original shot slots. With checkpoints we
/// can jump to the first block whose end is strictly greater than the draw.
fn sample_sorted(
    amplitudes: &[Complex64],
    ends: Option<&[f64]>,
    mut draws: &[(f64, usize)],
    mut emit: impl FnMut(usize, usize),
) {
    while let Some(&(draw, _)) = draws.first() {
        let (offset, mut end, chunk) = if let Some(ends) = ends {
            let block = ends.partition_point(|&end| end <= draw);
            if block == ends.len() {
                break;
            }
            let start = block * CDF_BLOCK;
            (
                start,
                if block == 0 { 0.0 } else { ends[block - 1] },
                &amplitudes[start..(start + CDF_BLOCK).min(amplitudes.len())],
            )
        } else {
            (0, 0.0, amplitudes)
        };
        for (i, amplitude) in chunk.iter().enumerate() {
            end += amplitude.norm_sqr();
            while let Some((&(draw, shot), rest)) = draws.split_first() {
                if draw >= end {
                    break;
                }
                emit(shot, offset + i);
                draws = rest;
            }
            if draws.is_empty() {
                return;
            }
        }
        if ends.is_none() {
            break;
        }
    }
    // A rounded upper endpoint selects the last positive weight, even when
    // adding that weight was too small to change the cumulative sum.
    if !draws.is_empty() {
        let last = amplitudes
            .iter()
            .rposition(|a| a.norm_sqr() > 0.0)
            .unwrap_or(0);
        for &(_, shot) in draws {
            emit(shot, last);
        }
    }
}

/// Visit the physical wires set in a factor-local basis index.
fn set_wires(wires: &[u32], mut local: usize, mut set: impl FnMut(u32)) {
    while local != 0 {
        let bit = local.trailing_zeros() as usize;
        set(wires[bit]);
        local &= local - 1;
    }
}

impl Factor {
    /// Return the local index of the lowest occupied physical outcome, and
    /// a local mask of the bits varying over the support. SWAP may permute
    /// the physical wires into a different order from the tensor's local bits.
    fn support(&self) -> (usize, usize) {
        let mut occupied = self
            .amplitudes()
            .iter()
            .enumerate()
            .filter_map(|(i, &a)| (a != Complex64::ZERO).then_some(i));
        let mut minimum = occupied.next().expect("normalized factor has support");
        let mut varying = 0;
        for local in occupied {
            let diff = minimum ^ local;
            varying |= diff;
            if minimum != 0 {
                // Physical order is decided by the highest differing wire.
                let high_bit = (0..self.wires.len())
                    .filter(|&bit| diff & (1 << bit) != 0)
                    .max_by_key(|&bit| self.wires[bit])
                    .unwrap();
                if local & (1 << high_bit) == 0 {
                    minimum = local;
                }
            }
            if minimum == 0 && varying == self.amplitudes().len() - 1 {
                break;
            }
        }
        (minimum, varying)
    }
}

#[cfg(not(target_arch = "wasm32"))]
fn parallel_probability_one(values: &[Complex64], bit: usize) -> Option<f32> {
    use rayon::prelude::*;

    // Both reductions add the same nonnegative, rounded binary64 weights.
    // Along any path there are at most n additions. With u = EPSILON/2, a
    // sum lies within (1 +/- u)^n of the exact sum. Comparing two ratios
    // costs at most ((1+u)/(1-u))^(2n+2), including their divisions.
    // 8*n*u leaves slack for rounding the interval endpoints as well.
    let margin = 4.0 * values.len() as f64 * f64::EPSILON;
    if margin >= f32::EPSILON as f64 / 2.0 {
        return None;
    }
    const BLOCK: usize = 4096;
    let stride = 1 << bit;
    let weight = |v: &[Complex64]| v.iter().map(Complex64::norm_sqr).sum::<f64>();
    let (off, on) = values
        .par_chunks(BLOCK)
        .enumerate()
        .map(|(i, tile)| {
            if stride >= BLOCK {
                let mass = weight(tile);
                if i * BLOCK & stride == 0 {
                    (mass, 0.0)
                } else {
                    (0.0, mass)
                }
            } else {
                let mut off = 0.0;
                let mut on = 0.0;
                for pair in tile.chunks_exact(2 * stride) {
                    let (a, b) = pair.split_at(stride);
                    off += weight(a);
                    on += weight(b);
                }
                (off, on)
            }
        })
        .reduce(|| (0.0, 0.0), |(a, b), (c, d)| (a + c, b + d));
    let total = off + on;
    if !total.is_normal() || total >= f64::MAX / 2.0 {
        return None;
    }
    if on == 0.0 {
        return Some(0.0);
    }
    let p = on / total;
    if !p.is_normal() {
        return None;
    }
    let lower = (p * (1.0 - margin)) as f32;
    let upper = (p * (1.0 + margin)) as f32;
    (lower == upper).then_some(lower)
}

impl GroupedState {
    /// Physical wires stored in the same factor as `wire`, in local amplitude-bit order.
    /// A single entry means the simulator represents this wire independently.
    pub fn group_wires(&self, wire: usize) -> Option<&[u32]> {
        let slot = *self.wire_locations.get(wire)? as usize;
        if let Some(factor) = self.factors.get(slot) {
            Some(&factor.wires)
        } else {
            Some(&self.phase.as_ref()?.wires)
        }
    }

    /// The largest factor width used for this state, including single-wire factors.
    pub fn largest_group_size(&self) -> usize {
        self.factors
            .iter()
            .map(|factor| factor.wires.len())
            .chain(self.phase.iter().map(|s| s.wires.len()))
            .max()
            .unwrap_or(0)
    }

    /// Number of complex amplitude slots retained across all factors.
    /// A phase factor stores one magnitude and discrete phase terms.
    pub fn stored_amplitudes(&self) -> usize {
        self.factors
            .iter()
            .map(|f| match &f.state {
                FactorState::Single(_) => 2,
                FactorState::Group(values) => values.capacity(),
            })
            .sum()
    }

    /// Complex amplitude at a global computational-basis index. Bit 0 selects
    /// q0; the higher bits of a u128 index in a wider register are zero.
    pub fn amplitude(&self, index: u128) -> Option<Complex64> {
        if self.num_qubits < u128::BITS as usize && index >> self.num_qubits != 0 {
            return None;
        }
        Some(self.amplitude_from_bits(|q| q < u128::BITS && index & (1u128 << q) != 0))
    }

    /// Computational-basis amplitude at an arbitrary-width index. For tiny joint
    /// amplitudes, [`Self::scaled_amplitude_wide`] retains the binary exponent.
    pub fn amplitude_wide(&self, index: &BasisIndex) -> Option<Complex64> {
        (index.bits() <= self.num_qubits as u64)
            .then(|| self.amplitude_from_bits(|q| index.bit(u64::from(q))))
    }

    /// Basis amplitude with the binary exponent retained across all group factors.
    /// Returns `None` outside the register and [`ScaledAmplitude::ZERO`] for an
    /// unoccupied address. Compact phase factors compute their exponent before
    /// conversion to binary64.
    pub fn scaled_amplitude_wide(&self, index: &BasisIndex) -> Option<ScaledAmplitude> {
        if index.bits() > self.num_qubits as u64 {
            return None;
        }
        let bit = |q: u32| index.bit(u64::from(q));
        let mut product = ScaledAmplitude::product_of(self.factor_amplitudes_at(&bit));
        if product != ScaledAmplitude::ZERO {
            if let Some(factor) = &self.phase {
                product = product.times(factor.state.scaled_amplitude(&factor.wires, bit));
            }
        }
        Some(product)
    }

    fn factor_amplitudes_at<'a>(
        &'a self,
        bit: &'a impl Fn(u32) -> bool,
    ) -> impl Iterator<Item = Complex64> + 'a {
        self.factors.iter().map(|factor| {
            let index = factor
                .wires
                .iter()
                .enumerate()
                .fold(0usize, |local, (i, &q)| local | (usize::from(bit(q)) << i));
            factor.amplitudes()[index]
        })
    }

    fn amplitude_from_bits(&self, bit: impl Fn(u32) -> bool) -> Complex64 {
        let singles_or_groups: Complex64 = self.factor_amplitudes_at(&bit).product();
        match &self.phase {
            Some(phase_factor) => {
                singles_or_groups * phase_factor.state.amplitude(&phase_factor.wires, bit)
            }
            None => singles_or_groups,
        }
    }

    /// Probability of measuring one on a single physical wire.
    pub fn probability_one(&self, wire: usize) -> Option<f32> {
        let slot = *self.wire_locations.get(wire)? as usize;
        let Some(factor) = self.factors.get(slot) else {
            return Some(
                self.phase
                    .as_ref()?
                    .state
                    .probability_one(slot - self.factors.len()),
            );
        };
        let bit = factor.local_bit(wire as u32);
        #[cfg(not(target_arch = "wasm32"))]
        if super::ordered_norm::uses_parallel_tiles(factor.amplitudes().len()) {
            if let Some(p) = parallel_probability_one(factor.amplitudes(), bit) {
                return Some(p);
            }
        }
        let mut one = 0.0;
        let mut total = 0.0;
        for (index, a) in factor.amplitudes().iter().enumerate() {
            let p = a.norm_sqr();
            total += p;
            if index & (1 << bit) != 0 {
                one += p;
            }
        }
        Some((one / total) as f32)
    }

    /// First occupied index and stride for registers up to 128 wires.
    /// For wider registers use [`Self::basis_slice_wide`].
    pub fn basis_slice(&self) -> (u128, u128) {
        assert!(
            self.num_qubits <= u128::BITS as usize,
            "use basis_slice_wide for this register"
        );
        let mut first = 0;
        let stride_bit = self.basis_support(|q| first |= 1u128 << q);
        (first, 1u128 << stride_bit)
    }

    /// Smallest occupied physical index and spacing set by the lowest varying
    /// wire. A single occupied index uses spacing one.
    pub fn basis_slice_wide(&self) -> (BasisIndex, BasisIndex) {
        let mut first = BasisIndex::default();
        let stride_bit = self.basis_support(|q| first.set_bit(u64::from(q), true));
        (first, BasisIndex::from(1u8) << stride_bit)
    }

    fn basis_support(&self, mut set_first: impl FnMut(u32)) -> u32 {
        let mut lowest_varying = None;
        if let Some(factor) = &self.phase {
            lowest_varying = factor.state.support(&factor.wires, &mut set_first);
        }
        for factor in &self.factors {
            let (minimum, varying) = factor.support();
            set_wires(&factor.wires, minimum, &mut set_first);
            set_wires(&factor.wires, varying, |q| {
                lowest_varying = Some(lowest_varying.unwrap_or(q).min(q));
            });
        }
        lowest_varying.unwrap_or(0)
    }

    /// Unit phase of the smallest occupied index, even if its joint amplitude underflows.
    pub fn reference_phase(&self) -> Complex64 {
        let mut phase = Complex64::ONE;
        for factor in &self.factors {
            let a = factor.amplitudes()[factor.support().0];
            let scaled = a / a.re.abs().max(a.im.abs());
            phase *= scaled / scaled.norm();
        }
        if let Some(factor) = &self.phase {
            phase *= factor.state.reference_phase(&factor.wires);
        }
        phase / phase.norm()
    }

    fn sampling_ends(&self, slot: usize) -> Option<&[f64]> {
        let amplitudes = self.factors[slot].amplitudes();
        if amplitudes.len() < 2 * CDF_BLOCK {
            return None;
        }
        // Keep metadata proportional to large factors, including on wide
        // circuits with millions of independent singleton wires.
        let factors = self.sampling_checkpoints.get_or_init(|| {
            self.factors
                .iter()
                .enumerate()
                .filter(|(_, f)| f.amplitudes().len() >= 2 * CDF_BLOCK)
                .map(|(slot, _)| FactorCheckpoints {
                    slot,
                    ends: Default::default(),
                })
                .collect()
        });
        let i = factors
            .binary_search_by_key(&slot, |f| f.slot)
            .expect("large factor indexed");
        Some(factors[i].ends.get_or_init(|| block_ends(amplitudes)))
    }

    /// Reproducible joint measurements packed into u128, for registers up to 128 wires.
    /// For wider registers use [`Self::sample_wide`].
    pub fn sample(&self, shots: u32, seed: u64) -> Vec<u128> {
        assert!(
            self.num_qubits <= u128::BITS as usize,
            "use sample_wide for this register"
        );
        self.sample_bits(shots, seed, |bits, q| *bits |= 1u128 << q)
    }

    /// Reproducible joint measurements over all wires, including correlations
    /// within factors. Large dense factors can retain one CDF endpoint per 4,096 amplitudes.
    pub fn sample_wide(&self, shots: u32, seed: u64) -> Vec<BasisIndex> {
        self.sample_bits(shots, seed, |bits: &mut BasisIndex, q| {
            bits.set_bit(u64::from(q), true)
        })
    }

    fn sample_bits<T: Default + Clone>(
        &self,
        shots: u32,
        seed: u64,
        mut set: impl FnMut(&mut T, u32),
    ) -> Vec<T> {
        let mut samples = vec![T::default(); shots as usize];
        if samples.is_empty() {
            return samples;
        }
        let mut rng = StdRng::seed_from_u64(seed);
        let mut cdf = Vec::new();
        let mut draws = Vec::new();
        for (slot, factor) in self.factors.iter().enumerate() {
            let amplitudes = factor.amplitudes();
            if amplitudes.len() <= samples.len() {
                // Binary search a small CDF. Reuse this table for the next factor.
                cdf.clear();
                let mut total = 0.0;
                let mut last = 0;
                cdf.extend(amplitudes.iter().enumerate().map(|(i, a)| {
                    let p = a.norm_sqr();
                    total += p;
                    if p > 0.0 {
                        last = i;
                    }
                    total
                }));
                for bits in &mut samples {
                    let draw = rng.gen::<f64>() * total;
                    let local = cdf[..last].partition_point(|&end| end <= draw);
                    set_wires(&factor.wires, local, |q| set(bits, q));
                }
            } else {
                let ends = self.sampling_ends(slot);
                let total = ends.map_or_else(
                    || amplitudes.iter().map(Complex64::norm_sqr).sum(),
                    |ends| ends[ends.len() - 1],
                );
                draws.clear();
                draws.extend((0..samples.len()).map(|i| (rng.gen::<f64>() * total, i)));
                draws.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
                sample_sorted(amplitudes, ends, &draws, |shot, local| {
                    set_wires(&factor.wires, local, |q| set(&mut samples[shot], q));
                });
            }
        }
        if let Some(phase_factor) = &self.phase {
            for bits in &mut samples {
                phase_factor
                    .state
                    .sample(&phase_factor.wires, &mut rng, |q| set(bits, q));
            }
        }
        samples
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circuit::Circuit;
    use crate::types::{Gate, Operation};

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn parallel_marginal_falls_back_at_a_binary32_midpoint() {
        let mut values = vec![Complex64::ZERO; 1 << 18];
        let half = values.len() / 2;
        // The two halves have mass 1/2 - 2^-25 and 1/2 + 2^-25.
        for k in 2i32..=25 {
            let x = 2.0_f64.powi(-((k + 1) / 2));
            values[k as usize] = Complex64::new(x, if k % 2 == 1 { x } else { 0.0 });
        }
        values[half] = Complex64::new(0.5, 0.5);
        values[half + 1] = Complex64::new(2.0_f64.powi(-13), 2.0_f64.powi(-13));
        assert_eq!(parallel_probability_one(&values, 17), None);
        values[half + 1] = Complex64::ZERO;
        values[2].re = 0.0;
        for bit in [0, 5, 12, 17] {
            let total: f64 = values.iter().map(Complex64::norm_sqr).sum();
            let one: f64 = values
                .iter()
                .enumerate()
                .filter(|(i, _)| i & (1 << bit) != 0)
                .map(|(_, z)| z.norm_sqr())
                .sum();
            assert_eq!(
                parallel_probability_one(&values, bit),
                Some((one / total) as f32)
            );
        }
    }

    #[test]
    fn checkpoint_boundaries_match_an_ordered_cdf() {
        let mut amplitudes = vec![Complex64::ZERO; CDF_BLOCK * 4 + 3];
        amplitudes[CDF_BLOCK - 1].re = 0.5;
        amplitudes[2 * CDF_BLOCK].im = 0.5;
        amplitudes[4 * CDF_BLOCK].re = 0.5;
        // Positive mass too small to advance the last binary64 endpoint.
        amplitudes[4 * CDF_BLOCK + 1].re = 2.0_f64.powi(-40);
        let ends = block_ends(&amplitudes);
        assert_eq!(&*ends, &[0.25, 0.25, 0.5, 0.5, 0.75]);
        let draws = [
            (0.0, 6),
            (f64::from_bits(0.25_f64.to_bits() - 1), 0),
            (0.25, 1),
            (0.25, 2),
            (0.5, 3),
            (f64::from_bits(0.75_f64.to_bits() - 1), 4),
            (0.75, 5),
        ];
        let expected = [
            CDF_BLOCK - 1,
            2 * CDF_BLOCK,
            2 * CDF_BLOCK,
            4 * CDF_BLOCK,
            4 * CDF_BLOCK,
            4 * CDF_BLOCK + 1,
            CDF_BLOCK - 1,
        ];
        for index in [None, Some(ends.as_ref())] {
            let mut got = [usize::MAX; 7];
            sample_sorted(&amplitudes, index, &draws, |shot, local| got[shot] = local);
            assert_eq!(got, expected);
        }
    }

    #[test]
    fn public_samplers_reuse_checkpoints_by_factor() {
        // Two disjoint GHZ factors with a singleton spectator between them.
        let mut circuit = Circuit::new(27);
        for first in [0u32, 14] {
            circuit
                .steps
                .push(vec![Operation::new(Gate::H, vec![first], vec![])]);
            for q in first + 1..first + 13 {
                circuit
                    .steps
                    .push(vec![Operation::new(Gate::CX, vec![first, q], vec![])]);
            }
        }
        let state = circuit.run_grouped_prefix(circuit.steps.len()).unwrap();
        assert!(state.sample(0, 42).is_empty());
        assert!(state.sampling_checkpoints.get().is_none());
        let packed = state.sample(256, 42);
        let indices = state.sampling_checkpoints.get().unwrap();
        assert_eq!(indices.len(), 2);
        let first_table = indices[0].ends.get().unwrap().as_ptr();
        assert!(indices
            .iter()
            .all(|index| index.ends.get().unwrap().len() == 2));
        assert_eq!(
            state.sample_wide(256, 42),
            packed
                .iter()
                .copied()
                .map(BasisIndex::from)
                .collect::<Vec<_>>()
        );
        assert_eq!(indices[0].ends.get().unwrap().as_ptr(), first_table);
        assert_eq!(state.sample(256, 42), packed);
        assert!(packed.iter().all(|&word| {
            let mask = (1 << 13) - 1;
            [0, mask].contains(&(word & mask))
                && word & (1 << 13) == 0
                && [0, mask].contains(&(word >> 14))
        }));
    }
}
