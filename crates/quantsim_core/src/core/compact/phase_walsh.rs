//! Exact Walsh readout on the free coordinates of a graph-phase amplitude sum.
use super::Circuit;
use crate::ScaledAmplitude;
use num_complex::Complex64;
use std::f64::consts::FRAC_1_SQRT_2;

pub(super) struct PhaseTable {
    local: Vec<usize>,
    values: Box<[[i32; 4]]>,
}

impl PhaseTable {
    pub(super) fn fits(free: u32, largest: u32) -> bool {
        // Bound the four-i32 table at 4 MiB and avoid expanding disjoint factors.
        free > 0 && free <= 18 && free <= largest
    }

    pub(super) fn pays_for_batch(free: u32, queries: u64) -> bool {
        // The public crossover sweep compares a transform with per-address contractions.
        queries >= 32 && queries.saturating_mul(256) >= 1u64 << free
    }

    // The planner calls this only after verifying that the local table fits.
    pub(super) fn setup_work(free: u32) -> u64 {
        (1u64 << free) * u64::from(free + 1)
    }

    pub(super) fn pays_after_decline(
        circuit: &Circuit,
        depth: usize,
        free: u32,
        queries: u64,
    ) -> bool {
        let work = Self::setup_work(free).saturating_add(queries.saturating_mul(u64::from(free)));
        work as f64 <= crate::grouped::estimated_factor_visits(circuit, depth)
    }

    pub(super) fn new(
        local: Vec<usize>,
        phase: impl Fn(usize) -> u8,
        edge: impl Fn(usize, usize) -> bool,
    ) -> Self {
        let values = walsh_coefficients(&local_phases(&local, phase, edge));
        Self { local, values }
    }

    pub(super) fn amplitude(
        &self,
        bit: impl Fn(usize) -> bool,
        phase: u8,
        halves: usize,
    ) -> Complex64 {
        let index = self
            .local
            .iter()
            .enumerate()
            .fold(0, |idx, (i, &q)| idx | (usize::from(bit(q)) << i));
        let mut rotated = [0i32; 4];
        super::cut_rank::add_rotated(&mut rotated, &self.values[index], phase);
        let [a, b, c, d] = rotated;
        let z = Complex64::new(small_real_part(a, b - d), small_real_part(c, b + d));
        ScaledAmplitude::from_half_power(z, halves).to_complex64()
    }
}

// Build the quadratic phase once in local bit order. The caller bounds the
// number of local wires before any exponential allocation.
pub(super) fn local_phases(
    local: &[usize],
    phase: impl Fn(usize) -> u8,
    edge: impl Fn(usize, usize) -> bool,
) -> Vec<u8> {
    let neighbor_masks: Vec<usize> = local
        .iter()
        .map(|&q| {
            local
                .iter()
                .enumerate()
                .fold(0, |mask, (i, &r)| mask | (usize::from(edge(q, r)) << i))
        })
        .collect();
    let mut phases = vec![0; 1 << local.len()];
    for path in 1..phases.len() {
        let i = path.trailing_zeros() as usize;
        let rest = path & (path - 1);
        let cz_sign = (neighbor_masks[i] & rest).count_ones() & 1;
        phases[path] = (phases[rest] + phase(local[i]) + 4 * cz_sign as u8) & 7;
    }
    phases
}

pub(super) fn walsh_coefficients<T>(phases: &[u8]) -> Box<[[T; 4]]>
where
    T: Copy + From<i8> + std::ops::Add<Output = T> + std::ops::Sub<Output = T>,
{
    let mut values: Vec<_> = phases
        .iter()
        .map(|&phase| {
            let mut coefficient = [T::from(0); 4];
            coefficient[(phase & 3) as usize] = T::from(if phase < 4 { 1 } else { -1 });
            coefficient
        })
        .collect();
    let mut stride = 1;
    while stride < values.len() {
        for block in values.chunks_exact_mut(2 * stride) {
            let (lo, hi) = block.split_at_mut(stride);
            for (a, b) in lo.iter_mut().zip(hi) {
                for (x, y) in a.iter_mut().zip(b) {
                    (*x, *y) = (*x + *y, *x - *y);
                }
            }
        }
        stride *= 2;
    }
    values.into_boxed_slice()
}

// At <=18 summed bits the integer conjugate norm fits exactly in i64. This
// preserves small differences through the single conversion to floating point.
fn small_real_part(a: i32, b: i32) -> f64 {
    let x = f64::from(a);
    let y = f64::from(b) * FRAC_1_SQRT_2;
    if x * y < 0.0 {
        let norm = 2 * i64::from(a).pow(2) - i64::from(b).pow(2);
        norm as f64 / (2.0 * (x - y))
    } else {
        x + y
    }
}
