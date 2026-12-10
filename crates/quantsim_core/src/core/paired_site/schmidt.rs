//! Physical Schmidt spectra on contiguous and interleaved partitions of a retained MPS.
use super::PairedSiteState;
use crate::{core::schmidt::SchmidtReadout, mps_ladder::CutOrder};
use nalgebra::{DMatrix, Dyn};

mod interleaved;

impl PairedSiteState {
    /// Inspect a physical cut of the retained MPS. Interleaved partitions use
    /// a bounded sweep that preserves both physical sides up to isometries.
    /// Returns `Ok(None)` when neither sweep direction fits the readout limits.
    pub fn cut_readout(
        &self,
        order: CutOrder,
        left_sites: usize,
    ) -> Result<Option<SchmidtReadout>, String> {
        let sites = order.site_count(self.num_qubits)?;
        if !(1..sites).contains(&left_sites) {
            return Err("The cut must have at least one site on each side.".into());
        }
        self.physical_cut(|q| q % sites < left_sites)
    }

    /// Schmidt rank and entropy of an arbitrary set of physical wires, with
    /// the same work and workspace limits as [`Self::cut_readout`].
    pub fn subsystem_schmidt(&self, wires: &[usize]) -> Result<Option<SchmidtReadout>, String> {
        let mut selected = vec![false; self.num_qubits];
        for &wire in wires {
            let bit = selected
                .get_mut(wire)
                .ok_or("Subsystem wire out of range.")?;
            if std::mem::replace(bit, true) {
                return Err("Duplicate subsystem wire.".into());
            }
        }
        if wires.is_empty() || wires.len() == self.num_qubits {
            return Ok(Some(SchmidtReadout {
                rank: 1,
                entropy_bits: 0.0,
            }));
        }
        self.physical_cut(|q| selected[q])
    }

    fn physical_cut(&self, left: impl Fn(usize) -> bool) -> Result<Option<SchmidtReadout>, String> {
        for prefix_is_left in [true, false] {
            // The final site of an odd register has a fixed, unphysical padding leg.
            let on_side = |q: usize, side: bool| q < self.num_qubits && left(q) == side;
            let last_prefix = self
                .sites
                .iter()
                .rposition(|s| s.iter().any(|&q| on_side(q, prefix_is_left)))
                .unwrap();
            let first_suffix = self
                .sites
                .iter()
                .position(|s| s.iter().any(|&q| on_side(q, !prefix_is_left)))
                .unwrap();
            if last_prefix > first_suffix {
                continue;
            }
            let matrix = if last_prefix == first_suffix {
                let tensor = self.state.tensor_at_center(last_prefix);
                let left = tensor.nrows() / 4;
                let prefix_leg = usize::from(on_side(self.sites[last_prefix][1], prefix_is_left));
                DMatrix::from_fn(2 * left, 2 * tensor.ncols(), |i, j| {
                    let physical = ((i / left) << prefix_leg) | ((j % 2) << (1 - prefix_leg));
                    tensor[(i % left + left * physical, j / 2)]
                })
            } else if self.state.center() <= last_prefix {
                self.state.tensor_at_center(last_prefix)
            } else {
                let tensor = self.state.tensor_at_center(first_suffix);
                let (left, right) = (tensor.nrows() / 4, tensor.ncols());
                tensor.reshape_generic(Dyn(left), Dyn(4 * right))
            };
            // Both outer factors are isometries. Only the center matrix
            // contributes nonzero singular values to the physical cut.
            return spectrum(matrix).map(Some);
        }
        interleaved::cut_matrix(self, left)
            .map(spectrum)
            .transpose()
    }
}

fn spectrum(matrix: DMatrix<num_complex::Complex64>) -> Result<SchmidtReadout, String> {
    let dim = matrix.nrows().min(matrix.ncols());
    let mut weights = matrix
        .try_svd_unordered(false, false, f64::EPSILON, 200 * dim)
        .ok_or("The MPS cut SVD did not converge.")?
        .singular_values;
    weights.apply(|s| *s *= *s);
    let trace = weights.sum();
    if !(trace > 0.0 && trace.is_finite()) {
        return Err("MPS cut readout requires a finite, nonzero state.".into());
    }
    Ok(SchmidtReadout::from_weights(weights.as_slice(), trace))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{
        paired_site::{BasisReadout, ColumnMps},
        schmidt::cut_readout,
    };
    use num_complex::{Complex32, Complex64};
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn physical_cuts_follow_the_actual_sites_in_either_direction() {
        let mut rng = StdRng::seed_from_u64(311);
        let tensors = [(1, 3), (3, 4), (4, 2), (2, 1)].map(|(l, r)| {
            DMatrix::from_fn(4 * l, r, |_, _| {
                Complex64::new(rng.gen::<f64>() - 0.5, rng.gen::<f64>() - 0.5)
            })
        });
        for sites in [
            [[0, 1], [3, 2], [4, 5], [7, 6]],
            [[4, 0], [1, 5], [6, 2], [3, 7]],
            [[6, 7], [5, 4], [2, 3], [1, 0]],
        ] {
            let mut state = PairedSiteState {
                state: ColumnMps::from_tensors(tensors.to_vec()).unwrap(),
                basis_readout: BasisReadout::General,
                num_qubits: 8,
                sites: sites.to_vec(),
            };
            let dense: Vec<_> = (0..256u32)
                .map(|i| {
                    let z = state.amplitude_wide(&i.into()).unwrap();
                    Complex32::new(z.re as f32, z.im as f32)
                })
                .collect();
            for center in [0, 2, 3] {
                state.state.move_center(center);
                for order in [CutOrder::WireOrder, CutOrder::PairedColumns] {
                    for cut in 1..order.site_count(8).unwrap() {
                        let actual = state.cut_readout(order, cut).unwrap().unwrap();
                        let expected = cut_readout(&dense, 8, order, cut).unwrap();
                        assert_eq!(actual.rank, expected.rank);
                        assert!((actual.entropy_bits - expected.entropy_bits).abs() < 2e-7);
                    }
                }
                assert_eq!(state.state.center(), center);
            }
        }
    }

    #[test]
    fn arbitrary_subsystems_match_dense_for_complex_and_weak_schmidt_modes() {
        // Two non-neighboring retained wires, a reversed physical leg and an
        // odd padded register. The second entangled pair is close to threshold.
        for (epsilon, expected_rank) in [(0.9e-6, 2), (2.0e-6, 4)] {
            let pair = |x: f64| {
                DMatrix::from_column_slice(
                    4,
                    1,
                    &[
                        Complex64::ONE,
                        Complex64::ZERO,
                        Complex64::ZERO,
                        Complex64::new(0., x),
                    ],
                )
            };
            let mut state = PairedSiteState {
                state: ColumnMps::from_tensors(vec![pair(1.), pair(epsilon), pair(0.)]).unwrap(),
                sites: vec![[3, 1], [0, 4], [2, 5]],
                num_qubits: 5,
                basis_readout: BasisReadout::General,
            };
            // Rotate one leg to introduce complex coherences in the dense reference.
            let rx = DMatrix::from_row_slice(
                2,
                2,
                &[
                    Complex64::from(0.8),
                    Complex64::new(0., -0.6),
                    Complex64::new(0., -0.6),
                    Complex64::from(0.8),
                ],
            );
            state.state.apply_one(0, 0, &rx);
            let selected = [0usize, 3, 1, 2, 4];
            let dense: Vec<_> = (0..32usize)
                .map(|address| {
                    let original = selected
                        .iter()
                        .enumerate()
                        .fold(0usize, |value, (bit, wire)| {
                            value | ((address >> bit & 1) << wire)
                        });
                    let z = state.amplitude_wide(&original.into()).unwrap();
                    Complex32::new(z.re as f32, z.im as f32)
                })
                .collect();
            let expected = cut_readout(&dense, 5, CutOrder::WireOrder, 2).unwrap();
            assert_eq!(expected.rank, expected_rank);
            for subset in [&selected[..2], &selected[2..]] {
                let actual = state.subsystem_schmidt(subset).unwrap().unwrap();
                assert_eq!(actual.rank, expected.rank);
                assert!((actual.entropy_bits - expected.entropy_bits).abs() < 2e-7);
            }
            assert!(state.subsystem_schmidt(&[5]).is_err());
            assert!(state.subsystem_schmidt(&[0, 0]).is_err());
            for subset in [&selected[..0], &selected[..]] {
                assert_eq!(
                    state.subsystem_schmidt(subset).unwrap().unwrap(),
                    SchmidtReadout {
                        rank: 1,
                        entropy_bits: 0.0
                    }
                );
            }
        }
    }

    #[test]
    fn many_split_sites_decline_before_building_an_exponential_matrix() {
        let pairs = 64;
        let state = PairedSiteState {
            state: ColumnMps::from_tensors(vec![
                DMatrix::from_column_slice(
                    4,
                    1,
                    &[1.0, 0., 0., 1.0].map(Complex64::from)
                );
                pairs
            ])
            .unwrap(),
            num_qubits: 2 * pairs,
            sites: (0..pairs).map(|q| [q, q + pairs]).collect(),
            basis_readout: BasisReadout::General,
        };
        assert_eq!(state.cut_readout(CutOrder::WireOrder, pairs), Ok(None));
        assert_eq!(
            state
                .cut_readout(CutOrder::PairedColumns, 1)
                .unwrap()
                .unwrap()
                .rank,
            1
        );
    }

    #[test]
    fn intra_site_cut_preserves_weak_modes_at_the_rank_threshold() {
        for (epsilon, rank) in [(0.9e-6, 1), (1.1e-6, 2)] {
            let tensor =
                DMatrix::from_column_slice(4, 1, &[1.0, 0.0, 0.0, epsilon].map(Complex64::from));
            let state = PairedSiteState {
                state: ColumnMps::from_tensors(vec![tensor]).unwrap(),
                sites: vec![[1, 0]],
                num_qubits: 2,
                basis_readout: BasisReadout::General,
            };
            let actual = state.cut_readout(CutOrder::WireOrder, 1).unwrap().unwrap();
            assert_eq!(actual.rank, rank);
            assert!(actual.entropy_bits > 0.0);
            assert!(state.cut_readout(CutOrder::WireOrder, 0).is_err());
        }
    }
}
