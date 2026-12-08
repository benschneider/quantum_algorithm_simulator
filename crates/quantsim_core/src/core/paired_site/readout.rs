use super::{BasisReadout, ColumnMps, PairedSiteState};
use crate::BasisIndex;
use nalgebra::DVector;
use num_complex::Complex64;

/// Wire marginals and an occupied basis address for the editor waveform.
pub struct PairedSiteReadout {
    pub probability_one: Vec<f32>,
    pub window: (BasisIndex, BasisIndex),
    pub reference_phase: Complex64,
}

/// At the orthogonality center, each physical slice norm is its Born mass.
pub(super) fn center_masses(state: &mut ColumnMps, site: usize) -> [f64; 4] {
    state.move_center(site);
    let tensor = &state.tensors()[site];
    let left = tensor.nrows() / 4;
    std::array::from_fn(|p| tensor.rows(p * left, left).norm_squared())
}

impl PairedSiteState {
    pub fn computational_readout(&self) -> PairedSiteReadout {
        let n = self.num_qubits;
        if matches!(self.basis_readout, BasisReadout::BellPairs) {
            return PairedSiteReadout {
                probability_one: vec![0.5; n],
                window: (BasisIndex::ZERO, 1u8.into()),
                reference_phase: Complex64::ONE,
            };
        }

        // Keep roundoff from a QR or a destructive interference from identifying
        // an effectively empty branch as the default waveform reference.
        let support_floor = (32.0 * f64::EPSILON).powi(2);
        let mut state = self.state.clone();
        let mut probability_one = vec![0.0; n];
        let mut lowest_varying = None;
        for (site, &wires) in self.sites.iter().enumerate() {
            let mass = center_masses(&mut state, site);
            let total: f64 = mass.iter().sum();
            for (bit, wire) in wires.into_iter().enumerate() {
                if wire >= n {
                    continue;
                }
                let mask = 1 << bit;
                let zero = mass[0] + mass[3 ^ mask];
                let one = mass[mask] + mass[3];
                probability_one[wire] = (one / total) as f32;
                if one.min(zero) > total * support_floor {
                    lowest_varying = Some(lowest_varying.unwrap_or(wire).min(wire));
                }
            }
        }

        // Linear layouts place higher wire pairs to the right. With the center
        // at the last site every left prefix is isometric, so each slice norm
        // gives the conditional mass of a digit. Renormalize after each choice
        // to retain the phase even when the full amplitude would underflow.
        let mut reference = BasisIndex::ZERO;
        let mut suffix = DVector::from_element(1, Complex64::ONE);
        for (tensor, &[a, b]) in state.tensors().iter().zip(&self.sites).rev() {
            let rows = tensor.nrows() / 4;
            let digits = if a < b { [0, 1, 2, 3] } else { [0, 2, 1, 3] };
            for digit in digits {
                let branch = tensor.rows(digit * rows, rows) * &suffix;
                let mass = branch.norm_squared();
                if mass > support_floor {
                    if digit & 1 != 0 && a < n {
                        reference.set_bit(a as u64, true);
                    }
                    if digit & 2 != 0 && b < n {
                        reference.set_bit(b as u64, true);
                    }
                    suffix = branch.unscale(mass.sqrt());
                    break;
                }
            }
        }
        PairedSiteReadout {
            probability_one,
            window: (
                reference,
                BasisIndex::from(1u8) << lowest_varying.unwrap_or(0),
            ),
            reference_phase: suffix[0],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::paired_site::ColumnMps;
    use nalgebra::DMatrix;

    #[test]
    fn reversed_legs_preserve_physical_wire_marginals_and_reference() {
        // q0 is one; (q3,q2) is in i (|0,1> + |1,0>)/sqrt(2).
        let low = DMatrix::from_column_slice(4, 1, &[0., 1., 0., 0.].map(Complex64::from));
        let high = DMatrix::from_column_slice(
            4,
            1,
            &[0., 0.5_f64.sqrt(), 0.5_f64.sqrt(), 0.].map(|x| Complex64::I * x),
        );
        let state = PairedSiteState {
            num_qubits: 4,
            state: ColumnMps::from_tensors(vec![low, high]).unwrap(),
            sites: vec![[0, 1], [3, 2]],
            basis_readout: BasisReadout::General,
        };
        assert!(state.amplitude_wide(&5u8.into()).unwrap().norm() > 0.7);
        let readout = state.computational_readout();
        assert_eq!(readout.probability_one, [1., 0., 0.5, 0.5]);
        assert_eq!(readout.window, (5u8.into(), 4u8.into()));
        assert!((readout.reference_phase - Complex64::I).norm() < 1e-12);
    }
}
