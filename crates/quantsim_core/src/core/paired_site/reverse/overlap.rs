use crate::core::paired_site::ColumnMps;
use nalgebra::{DMatrix, DMatrixView, Dyn};
use num_complex::Complex64;

type Matrix = DMatrix<Complex64>;

// Each physical slice is left × right. Flattening the physical and right
// indices lets us contract one left environment with all four slices.
pub(super) fn unfold(site: &Matrix) -> DMatrixView<'_, Complex64> {
    DMatrixView::from_slice(site.as_slice(), site.nrows() / 4, 4 * site.ncols())
}

pub(super) fn absorb_left(left: &Matrix, ket: &Matrix) -> Matrix {
    (left * unfold(ket)).reshape_generic(Dyn(4 * left.nrows()), Dyn(ket.ncols()))
}

pub(super) fn overlap_real(primal: &ColumnMps, dual: &ColumnMps) -> f64 {
    debug_assert_eq!(primal.columns(), dual.columns());
    if primal.columns() == 1 {
        return dual.tensors()[0].dotc(&primal.tensors()[0]).re;
    }
    let mut left = Matrix::identity(1, 1);
    for (ket, bra) in primal.tensors().iter().zip(dual.tensors()) {
        left = bra.ad_mul(&absorb_left(&left, ket));
    }
    left[(0, 0)].re
}

/// Contract 2 Re ⟨dual|(-iY/2)ᵦ|primal⟩ for both physical bits at every site.
/// All insertions share the unmodified overlap to their left and right.
pub(super) fn ry_derivatives(primal: &ColumnMps, dual: &ColumnMps) -> Vec<[f64; 2]> {
    debug_assert_eq!(primal.columns(), dual.columns());
    let ket_sites = primal.tensors();
    let bra_sites = dual.tensors();
    if ket_sites.len() == 1 {
        return vec![[0, 1].map(|bit| site_ry_derivative(&ket_sites[0], &bra_sites[0], bit))];
    }
    let mut suffixes = Vec::with_capacity(primal.columns());
    suffixes.push(Matrix::identity(1, 1));
    for site in (1..primal.columns()).rev() {
        let right = suffixes.last().unwrap();
        let joined = &ket_sites[site] * right;
        suffixes.push(unfold(&joined) * unfold(&bra_sites[site]).adjoint());
    }

    let mut gradients = Vec::with_capacity(primal.columns());
    let mut left = Matrix::identity(1, 1);
    for (site, (ket, bra)) in ket_sites.iter().zip(bra_sites).enumerate() {
        let absorbed = absorb_left(&left, ket);
        let center = &absorbed * suffixes.pop().unwrap();
        gradients.push([0, 1].map(|bit| site_ry_derivative(&center, bra, bit)));
        if site + 1 < primal.columns() {
            left = bra.ad_mul(&absorbed);
        }
    }
    gradients
}

/// Real overlap with the Ry generator inserted on a physical bit.
pub(super) fn site_ry_derivative(ket: &Matrix, bra: &Matrix, bit: usize) -> f64 {
    let rows = ket.nrows() / 4;
    let mask = 1 << bit;
    let mut sum = 0.;
    for p in 0..4 {
        // -iY maps |0⟩ to |1⟩ and |1⟩ to -|0⟩.
        let term = bra
            .rows((p ^ mask) * rows, rows)
            .dotc(&ket.rows(p * rows, rows))
            .re;
        sum += if p & mask == 0 { term } else { -term };
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unequal_bonds_and_complex_phases_match_explicit_insertions() {
        fn state(bonds: &[usize; 4], offset: f64) -> ColumnMps {
            let tensors = bonds.windows(2).enumerate().map(|(site, b)| {
                Matrix::from_fn(4 * b[0], b[1], |r, c| {
                    let x = offset + (r + 5 * c + 7 * site) as f64;
                    Complex64::new((x * 0.31).cos(), (x * 0.73).sin()) / 4.
                })
            });
            ColumnMps::from_tensors(tensors.collect()).unwrap()
        }
        let primal = state(&[1, 2, 1, 1], 1.5);
        let dual = state(&[1, 1, 3, 1], -0.3);
        let amplitudes = |s: &ColumnMps| -> Vec<_> {
            (0..64)
                .map(|index| s.basis_amplitude((0..3).map(|site| (index >> (2 * site)) & 3)))
                .collect()
        };
        let a = amplitudes(&primal);
        let b = amplitudes(&dual);
        let energy = a
            .iter()
            .zip(&b)
            .map(|(k, d)| (d.conj() * k).re)
            .sum::<f64>();
        assert!((overlap_real(&primal, &dual) - energy).abs() < 1e-13);
        for (wire, actual) in ry_derivatives(&primal, &dual).iter().flatten().enumerate() {
            let mask = 1 << wire;
            let expected = a
                .iter()
                .enumerate()
                .map(|(p, k)| {
                    let value = (b[p ^ mask].conj() * k).re;
                    if p & mask == 0 {
                        value
                    } else {
                        -value
                    }
                })
                .sum::<f64>();
            assert!((actual - expected).abs() < 1e-13);
        }
    }
}
