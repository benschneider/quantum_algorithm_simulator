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

/// Mixed ket/bra contractions at cuts, measured in sites from either end.
/// Between rotation checkpoints both states have crossed the same interval
/// of gates. Products touching only unchanged tensors are bitwise reusable.
pub(super) struct Environments {
    sites: usize,
    left: Vec<Matrix>,
    right: Vec<Matrix>,
}

impl Environments {
    pub(super) fn new(sites: usize) -> Self {
        Self {
            sites,
            left: vec![Matrix::identity(1, 1)],
            right: vec![Matrix::identity(1, 1)],
        }
    }

    pub(super) fn invalidate(&mut self, step: &super::Step) {
        use super::{Location, Step};
        let (first, last) = match step {
            Step::Rotations(gates) => site_range(gates),
            Step::Unitary(Location::One(w), _, _) => (w.site, w.site),
            Step::Unitary(Location::Rung(i), _, _) => (*i, *i),
            // A leg update can move the MPS orthogonality center and refactor
            // sites outside the two gate operands.
            Step::LegCz(_) | Step::Unitary(Location::Leg(_), _, _) => (0, self.sites - 1),
        };
        self.left.truncate(first + 1);
        self.right.truncate(self.sites - last);
    }

    pub(super) fn write_derivatives(
        &mut self,
        primal: &ColumnMps,
        dual: &ColumnMps,
        gates: &[(usize, super::Wire)],
        norm_squared: f64,
        gradient: &mut [f64],
    ) {
        let ket = primal.tensors();
        let bra = dual.tensors();
        if self.sites == 1 {
            for &(slot, w) in gates {
                gradient[slot] = site_ry_derivative(&ket[0], &bra[0], w.bit) / norm_squared;
            }
            return;
        }
        let (first, last) = site_range(gates);
        let left = &mut self.left;
        let right = &mut self.right;
        let end = self.sites;
        #[cfg(not(target_arch = "wasm32"))]
        let parallel = last.saturating_sub(left.len() - 1) >= 4
            && (end - first).saturating_sub(right.len()) >= 4
            && rayon::current_num_threads() > 1;
        let mut prefix = || {
            while left.len() <= last {
                let i = left.len() - 1;
                let absorbed = absorb_left(left.last().unwrap(), &ket[i]);
                left.push(bra[i].ad_mul(&absorbed));
            }
        };
        let mut suffix = || {
            while right.len() < end - first {
                let i = end - right.len();
                let joined = &ket[i] * right.last().unwrap();
                right.push(unfold(&joined) * unfold(&bra[i]).adjoint());
            }
        };
        #[cfg(not(target_arch = "wasm32"))]
        if parallel {
            rayon::join(prefix, suffix);
        } else {
            prefix();
            suffix();
        }
        #[cfg(target_arch = "wasm32")]
        {
            prefix();
            suffix();
        }
        for group in gates.chunk_by(|a, b| a.1.site == b.1.site) {
            let i = group[0].1.site;
            let center = absorb_left(&left[i], &ket[i]) * &right[end - 1 - i];
            for &(slot, w) in group {
                gradient[slot] = site_ry_derivative(&center, &bra[i], w.bit) / norm_squared;
            }
        }
    }
}

fn site_range(gates: &[(usize, super::Wire)]) -> (usize, usize) {
    gates.iter().fold((usize::MAX, 0), |(min, max), (_, w)| {
        (min.min(w.site), max.max(w.site))
    })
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
    fn cached_products_match_fresh_ones_across_local_and_leg_updates() {
        use super::super::{ry, Location, Step, Wire};
        let sites = 12;
        let mut primal = ColumnMps::new(sites);
        let mut dual = ColumnMps::new(sites);
        let mut cache = Environments::new(sites);
        let mut cx = Matrix::identity(4, 4);
        cx.swap_rows(2, 3);
        for i in 0..sites {
            primal.apply_one(i, 0, &ry(0.13 * i as f64, false));
            dual.apply_one(i, 0, &ry(0.37 + 0.07 * i as f64, false));
        }
        let angles = [0.28, -0.55, 0.39];
        for (j, i) in [1, 10, 5, 0, 9, 6, 2].into_iter().enumerate() {
            let w = Wire {
                site: i,
                bit: j % 2,
            };
            let change = match j % 4 {
                0 => Step::Unitary(Location::One(w), ry(0.6, false), ry(0.6, true)),
                1 => Step::Unitary(Location::Rung(i), cx.clone(), cx.clone()),
                2 => Step::Unitary(Location::Leg(w), cx.clone(), cx.clone()),
                _ => Step::Rotations(vec![
                    (0, w),
                    (
                        1,
                        Wire {
                            site: sites - 1 - i,
                            bit: 1,
                        },
                    ),
                ]),
            };
            change.apply(&mut primal, &angles, true).unwrap();
            change.apply(&mut dual, &angles, true).unwrap();
            cache.invalidate(&change);
            let gates = [
                (0, w),
                (
                    1,
                    Wire {
                        site: sites - 1 - i,
                        bit: 0,
                    },
                ),
                (2, w),
            ];
            let mut actual = [0.; 3];
            let mut expected = [0.; 3];
            cache.write_derivatives(&primal, &dual, &gates, 1., &mut actual);
            Environments::new(sites).write_derivatives(&primal, &dual, &gates, 1., &mut expected);
            assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
        }
    }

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
        let gates: Vec<_> = (0..6)
            .map(|q| {
                (
                    q,
                    super::super::Wire {
                        site: q / 2,
                        bit: q % 2,
                    },
                )
            })
            .collect();
        let mut g = vec![0.; 6];
        Environments::new(3).write_derivatives(&primal, &dual, &gates, 1., &mut g);
        for (wire, actual) in g.iter().enumerate() {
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
