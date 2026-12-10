use crate::mps_ladder::CutOrder;
use nalgebra::{linalg::SymmetricEigen, Complex, DMatrix, DVector};

/// Bounds the balanced reduced density matrix to 256 × 256 on desktop and web.
pub const MAX_SCHMIDT_QUBITS: usize = 16;

pub(super) const RANK_WEIGHT_THRESHOLD: f64 = 1e-12;

/// A numerical readout of a pure state's bipartite Schmidt spectrum.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SchmidtReadout {
    /// Number of Schmidt coefficients larger than 1e-6 times the state norm.
    pub rank: usize,
    /// Von Neumann entropy in bits, using all positive normalized eigenvalues.
    pub entropy_bits: f64,
}

/// Entanglement across a physical cut when numerical rank counting can be bounded separately.
#[derive(Clone, Debug, PartialEq)]
pub struct CutSpectrumSummary {
    /// Number of global normalized Schmidt coefficients above 1e-6. A
    /// bounded product count can decline while the entropy remains available.
    pub rank: Option<u64>,
    /// Algebraic rank when the nonzero support of the stored factors proves it.
    pub certified_rank: Option<crate::BasisIndex>,
    /// Entropy in bits, including modes below the numerical rank threshold.
    pub entropy_bits: f64,
}

impl From<SchmidtReadout> for CutSpectrumSummary {
    fn from(value: SchmidtReadout) -> Self {
        Self {
            rank: Some(value.rank as u64),
            certified_rank: None,
            entropy_bits: value.entropy_bits,
        }
    }
}

/// Inspect the partition after the first `left_sites` in the chosen MPS order.
/// Wire q0 is the least significant basis bit. For paired columns, a left
/// site includes the corresponding wires from both halves of the register.
pub fn cut_readout(
    state: &[Complex<f32>],
    wires: usize,
    order: CutOrder,
    left_sites: usize,
) -> Result<SchmidtReadout, String> {
    if wires > MAX_SCHMIDT_QUBITS {
        return Err(format!(
            "Dense cut readout supports up to {MAX_SCHMIDT_QUBITS} qubits."
        ));
    }
    let sites = order.site_count(wires)?;
    if left_sites == 0 || left_sites >= sites {
        return Err("The cut must have at least one site on each side.".into());
    }
    if state.len() != 1 << wires {
        return Err("The dense state length does not match the wire count.".into());
    }
    let low_bits = (1usize << left_sites) - 1;
    let left_mask = match order {
        CutOrder::WireOrder => low_bits,
        CutOrder::PairedColumns => low_bits | (low_bits << sites),
    };
    let spectrum = cut_weights(state.len(), left_mask, true, |index| {
        let z = state[index];
        Complex::new(f64::from(z.re), f64::from(z.im))
    })?;
    Ok(SchmidtReadout::from_weights(
        spectrum.weights.as_slice(),
        spectrum.trace,
    ))
}

fn subsets(mask: usize) -> impl Iterator<Item = usize> {
    std::iter::successors(Some(0usize), move |&bits| {
        (bits != mask).then(|| bits.wrapping_sub(mask) & mask)
    })
}

pub(super) struct LocalSpectrum {
    pub weights: DVector<f64>,
    pub trace: f64,
    pub certified_rank: Option<usize>,
}

// Both callers validate the dimensions and price the smaller Gram matrix.
pub(super) fn cut_weights(
    entries: usize,
    left_mask: usize,
    allow_gram: bool,
    amplitude_at: impl Fn(usize) -> Complex<f64>,
) -> Result<LocalSpectrum, String> {
    let right_mask = (entries - 1) ^ left_mask;
    let (small, large) = if left_mask.count_ones() <= right_mask.count_ones() {
        (left_mask, right_mask)
    } else {
        (right_mask, left_mask)
    };

    let offsets: Vec<_> = subsets(small).collect();
    let dim = offsets.len();
    let (weights, trace, certified_rank) =
        if let Some((weights, rank)) = disjoint_stars(&offsets, large, &amplitude_at)? {
            let trace = weights.sum();
            (weights, trace, Some(rank))
        } else {
            if !allow_gram {
                return Err("The crossing factors exceed the grouped cut readout limit.".into());
            }
            // Trace out the larger side. Only the lower Hermitian triangle
            // is needed by the eigensolver.
            let mut reduced = DMatrix::zeros(dim, dim);
            let mut column = DVector::zeros(dim);
            for outer in subsets(large) {
                for (entry, &inner) in column.iter_mut().zip(&offsets) {
                    let z = amplitude_at(outer | inner);
                    if !z.re.is_finite() || !z.im.is_finite() {
                        return Err("Dense cut readout requires finite amplitudes.".into());
                    }
                    *entry = z;
                }
                let mut nonzero = column
                    .iter()
                    .enumerate()
                    .filter(|(_, z)| **z != Complex::ZERO);
                if let Some((i, z)) = nonzero.next() {
                    if nonzero.next().is_none() {
                        reduced[(i, i)] += Complex::from(z.norm_sqr());
                    } else {
                        reduced.hegerc(Complex::ONE, &column, &column, Complex::ONE);
                    }
                }
            }
            let trace = reduced.trace().re;
            let eig = SymmetricEigen::try_new(reduced, f64::EPSILON, 200 * dim)
                .ok_or("The Schmidt eigensolver did not converge.")?;
            (eig.eigenvalues, trace, None)
        };
    if !(trace > 0. && trace.is_finite()) {
        return Err("Cut readout requires a finite, nonzero state.".into());
    }
    Ok(LocalSpectrum {
        weights,
        trace,
        certified_rank,
    })
}

// Independent support blocks with a single row or a single column each
// contribute one squared singular value: the block's squared Frobenius norm.
// Different blocks may have different orientations.
fn disjoint_stars(
    offsets: &[usize],
    large: usize,
    amplitude_at: &impl Fn(usize) -> Complex<f64>,
) -> Result<Option<(DVector<f64>, usize)>, String> {
    #[derive(Clone, Copy, PartialEq)]
    enum Row {
        Empty,
        SingleEntryColumns,
        SharedColumn,
    }
    let mut rows = vec![Row::Empty; offsets.len()];
    let mut weights = DVector::zeros(offsets.len());
    let mut occupied = Vec::new();
    let mut rank = 0;
    for outer in subsets(large) {
        occupied.clear();
        let mut weight = 0.;
        for (row, &inner) in offsets.iter().enumerate() {
            let z = amplitude_at(outer | inner);
            if !z.re.is_finite() || !z.im.is_finite() {
                return Err("Dense cut readout requires finite amplitudes.".into());
            }
            if z != Complex::ZERO {
                if rows[row] == Row::SharedColumn {
                    return Ok(None);
                }
                occupied.push(row);
                weight += z.norm_sqr();
            }
        }
        let Some(&first) = occupied.first() else {
            continue;
        };
        if occupied.len() == 1 {
            if rows[first] == Row::Empty {
                rank += 1;
                rows[first] = Row::SingleEntryColumns;
            }
        } else {
            for &row in &occupied {
                if rows[row] != Row::Empty {
                    return Ok(None);
                }
                rows[row] = Row::SharedColumn;
            }
            rank += 1;
        }
        weights[first] += weight;
    }
    Ok(Some((weights, rank)))
}

impl SchmidtReadout {
    pub(super) fn from_weights(weights: &[f64], trace: f64) -> Self {
        let mut rank = 0;
        let mut entropy_bits = 0.0;
        for &weight in weights {
            // Normalize away norm drift and clamp eigenvalues at numerical zero.
            // A Schmidt amplitude of 1e-6 has squared weight 1e-12.
            let p = (weight / trace).clamp(0.0, 1.0);
            if p > RANK_WEIGHT_THRESHOLD {
                rank += 1;
            }
            if p > 0.0 {
                entropy_bits -= p * p.log2();
            }
        }
        Self { rank, entropy_bits }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use CutOrder::{PairedColumns, WireOrder};

    #[test]
    fn paired_columns_put_both_rows_of_a_rung_on_the_same_side() {
        // Entangle q0 with q3 on a 2×3 ladder; include a relative phase
        // to check conjugation in the reduced density matrix.
        let mut state = vec![Complex::ZERO; 64];
        state[0] = Complex::new(0.6, 0.0);
        state[1 | (1 << 3)] = Complex::new(0.0, 0.8);
        for cut in [1, 2] {
            let same_side = cut_readout(&state, 6, PairedColumns, cut).unwrap();
            assert_eq!(same_side.rank, 1);
            assert!(same_side.entropy_bits.abs() < 1e-12);
        }
        let split = cut_readout(&state, 6, WireOrder, 1).unwrap();
        assert_eq!(split.rank, 2);
        assert!((split.entropy_bits - 0.9426831893).abs() < 1e-7);
        state.swap(1 | (1 << 3), 1 | (1 << 5));
        for cut in [1, 2] {
            assert_eq!(cut_readout(&state, 6, PairedColumns, cut).unwrap(), split);
        }
    }

    #[test]
    fn numerical_rank_resolves_weak_weights_above_the_f32_readout_threshold() {
        let mut state = vec![Complex::ZERO; 4];
        state[0] = Complex::ONE;
        for (coefficient, rank) in [(1e-5, 2), (1e-7, 1)] {
            state[3] = Complex::new(0.0, coefficient);
            let readout = cut_readout(&state, 2, WireOrder, 1).unwrap();
            assert_eq!(readout.rank, rank);
            assert!(readout.entropy_bits > 0.0);
        }
    }

    #[test]
    fn rotated_schmidt_modes_survive_rounding_to_f32() {
        // Three orthogonal Fourier modes on each side, with Schmidt weights
        // 1/2, 3/10 and 1/5. Every amplitude can be complex and nonzero.
        let weights: [f64; 3] = [0.5, 0.3, 0.2];
        let state: Vec<_> = (0..256)
            .map(|basis| {
                let (a, b) = (basis & 15, basis >> 4);
                let amplitude: Complex<f64> = weights
                    .iter()
                    .enumerate()
                    .map(|(k, w)| {
                        let angle = std::f64::consts::TAU * (k * a + (k + 1) * b) as f64 / 16.0;
                        Complex::from_polar(w.sqrt() / 16.0, angle)
                    })
                    .sum();
                Complex::new(amplitude.re as f32, amplitude.im as f32)
            })
            .collect();
        let measured = cut_readout(&state, 8, WireOrder, 4).unwrap();
        let entropy: f64 = weights.iter().map(|p| -p * p.log2()).sum();
        assert_eq!(measured.rank, 3);
        assert!((measured.entropy_bits - entropy).abs() < 1e-7);
    }

    #[test]
    fn support_certificate_matches_svd_for_all_three_by_three_patterns() {
        for pattern in 1u16..512 {
            let a = DMatrix::from_fn(3, 3, |row, col| {
                let i = 3 * row + col;
                if pattern & (1 << i) == 0 {
                    Complex::ZERO
                } else {
                    Complex::from_polar(1.0 + i as f64, 0.41 * (1 + row * col) as f64)
                }
            });
            let star_blocks = (0..3).all(|r| {
                (0..3).all(|c| {
                    a[(r, c)] == Complex::ZERO
                        || a.row(r).iter().filter(|z| **z != Complex::ZERO).count() == 1
                        || a.column(c).iter().filter(|z| **z != Complex::ZERO).count() == 1
                })
            });
            let actual = cut_weights(16, 3, true, |i| {
                let (r, c) = (i % 4, i / 4);
                if r < 3 && c < 3 {
                    a[(r, c)]
                } else {
                    Complex::ZERO
                }
            })
            .unwrap();
            let sv = a.svd(false, false).singular_values;
            assert_eq!(
                actual.certified_rank,
                star_blocks.then(|| sv.iter().filter(|x| **x > 1e-10).count()),
                "pattern {pattern}"
            );
            let mut weights = actual.weights.as_slice().to_vec();
            weights.sort_by(|a, b| b.total_cmp(a));
            for (i, value) in weights.into_iter().enumerate() {
                assert!(
                    (value - sv.get(i).map_or(0., |x| x * x)).abs() < 1e-10,
                    "pattern {pattern}"
                );
            }
        }
    }

    #[test]
    fn subnormal_squared_weight_keeps_its_support_rank() {
        let s = cut_weights(16, 3, true, |i| match i {
            0 | 1 => Complex::ONE,
            6 | 7 => Complex::new(0., 1e-200),
            _ => Complex::ZERO,
        })
        .unwrap();
        assert_eq!(s.certified_rank, Some(2));
        assert_eq!(
            SchmidtReadout::from_weights(s.weights.as_slice(), s.trace).rank,
            1
        );
    }

    #[test]
    fn malformed_cuts_and_invalid_states_return_errors() {
        let state = vec![Complex::ZERO; 4];
        for (wires, order, cut) in [
            (2, WireOrder, 0),
            (2, WireOrder, 2),
            (3, PairedColumns, 1),
            (usize::MAX, WireOrder, 1),
            (6, PairedColumns, 1),
        ] {
            assert!(cut_readout(&state, wires, order, cut).is_err());
        }
        assert!(cut_readout(&state, 2, WireOrder, 1).is_err());
        let mut invalid = state;
        invalid[2] = Complex::new(f32::NAN, 1.0);
        assert!(cut_readout(&invalid, 2, WireOrder, 1).is_err());
    }
}
