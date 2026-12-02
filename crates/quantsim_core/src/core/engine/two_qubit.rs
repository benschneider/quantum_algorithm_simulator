use super::PARALLEL_GRAIN;
use nalgebra_sparse::CsrMatrix;
use num_complex::Complex32;
use rayon::prelude::*;

// Each offset contributes four amplitudes. Keep work units as large as the
// contiguous slabs even when the two target bits are the highest in the state.
const QUARTETS_PER_TILE: usize = PARALLEL_GRAIN / 4;

pub(super) fn apply_high_gate(
    values: &mut [Complex32],
    matrix: &CsrMatrix<Complex32>,
    low: usize,
    high: usize,
) {
    let rows: [_; 4] = std::array::from_fn(|r| matrix.row(r));
    visit_quartets(values, low, high, |a, b, c, d| {
        for (((a, b), c), d) in a.iter_mut().zip(b).zip(c).zip(d) {
            let input = [*a, *b, *c, *d];
            for (target, row) in [a, b, c, d].into_iter().zip(&rows) {
                let mut amp = Complex32::default();
                for (&col, &coeff) in row.col_indices().iter().zip(row.values()) {
                    amp += coeff * input[col];
                }
                *target = if amp.is_finite() {
                    amp
                } else {
                    Complex32::default()
                };
            }
        }
    });
}

/// Each offset is one quartet in ascending local basis order. The visitor
/// receives disjoint slices for |00>, |01>, |10>, and |11>, respectively.
fn visit_quartets(
    values: &mut [Complex32],
    low: usize,
    high: usize,
    visit: impl Fn(&mut [Complex32], &mut [Complex32], &mut [Complex32], &mut [Complex32]) + Sync,
) {
    let lo = 1 << low;
    let hi = 1 << high;
    let parallel = super::use_parallel_kernels(values.len());
    let low_blocks = |lower: &mut [Complex32], upper: &mut [Complex32]| {
        for (l, u) in lower
            .chunks_exact_mut(2 * lo)
            .zip(upper.chunks_exact_mut(2 * lo))
        {
            let (a, b) = l.split_at_mut(lo);
            let (c, d) = u.split_at_mut(lo);
            if parallel && lo > QUARTETS_PER_TILE {
                (
                    a.par_chunks_mut(QUARTETS_PER_TILE),
                    b.par_chunks_mut(QUARTETS_PER_TILE),
                    c.par_chunks_mut(QUARTETS_PER_TILE),
                    d.par_chunks_mut(QUARTETS_PER_TILE),
                )
                    .into_par_iter()
                    .for_each(|(a, b, c, d)| visit(a, b, c, d));
            } else {
                visit(a, b, c, d);
            }
        }
    };
    let slab = |values: &mut [Complex32]| {
        for block in values.chunks_exact_mut(2 * hi) {
            let (lower, upper) = block.split_at_mut(hi);
            // Keep the low-bit pairs intact until both high-bit halves are paired.
            let span = 2 * lo.max(QUARTETS_PER_TILE);
            if parallel && hi > span {
                lower
                    .par_chunks_mut(span)
                    .zip(upper.par_chunks_mut(span))
                    .for_each(|(lower, upper)| low_blocks(lower, upper));
            } else {
                low_blocks(lower, upper);
            }
        }
    };
    if parallel {
        values
            .par_chunks_mut(PARALLEL_GRAIN.max(2 * hi))
            .for_each(slab);
    } else {
        slab(values);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{engine::QuantumState, types::Gate};

    #[test]
    fn high_wire_quartets_match_independent_csr_rows() {
        let matrix = CsrMatrix::try_from_csr_data(
            4,
            4,
            vec![0, 2, 2, 5, 6],
            vec![1, 3, 0, 1, 2, 0],
            vec![
                (0.0, 1.0),
                (0.5, -0.25),
                (0.75, 0.0),
                (0.0, -0.1),
                (-0.7, 0.4),
                (1.0, 0.0),
            ]
            .into_iter()
            .map(|(r, i)| Complex32::new(r, i))
            .collect(),
        )
        .unwrap();
        let mut input = QuantumState::new(17);
        for (i, v) in input.state_vector.iter_mut().enumerate() {
            *v = Complex32::new(i as f32 * 0.125, (i % 47) as f32 * 0.0625);
        }
        input.state_vector[0] = Complex32::new(-0.0, f32::from_bits(1));
        input.state_vector[1 << 15] = Complex32::new(f32::INFINITY, -0.0);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        for (low, high) in [(0, 16), (9, 15), (12, 16), (15, 16)] {
            let mut state = input.clone();
            pool.install(|| state.apply_sparse_gate(&matrix, &[low, high], &Gate::Custom));
            for (i, actual) in state.state_vector.iter().enumerate() {
                let base = i & !((1 << low) | (1 << high));
                let row = matrix.row(((i >> low) & 1) | (((i >> high) & 1) << 1));
                let mut expected = Complex32::default();
                for (&column, &coeff) in row.col_indices().iter().zip(row.values()) {
                    let j = base | ((column & 1) << low) | ((column >> 1) << high);
                    expected += coeff * input.state_vector[j];
                }
                if !expected.is_finite() {
                    expected = Complex32::default();
                }
                assert_eq!(actual.re.to_bits(), expected.re.to_bits());
                assert_eq!(actual.im.to_bits(), expected.im.to_bits());
            }
        }
    }
}
