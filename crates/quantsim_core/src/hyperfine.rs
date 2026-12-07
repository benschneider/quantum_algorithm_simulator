//! Isotropic hyperfine coupling of one spin-½ electron to one nuclear spin
//! in a static field along z. Frequencies represent energies divided by Planck's constant.
use num_complex::Complex32;

/// H/h = A I·S + B (γₑ S_z − γₙ I_z), using dimensionless spin operators.
/// Positive γₑ corresponds to the electron's negative magnetic moment.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpinHamiltonian {
    /// Twice the nuclear spin quantum number.
    pub twice_i: u8,
    pub coupling_mhz: f64,
    pub electron_mhz_per_mt: f64,
    pub nuclear_mhz_per_mt: f64,
}

/// One eigenstate of both the Hamiltonian and the total spin projection.
#[derive(Clone, Debug)]
pub struct SpinLevel {
    /// Twice the projection m_F = m_I + m_S on the field axis.
    pub twice_m: i16,
    pub energy_mhz: f64,
    /// Normalized product-basis coefficients. The electron bit is least significant
    /// (0 = down); the nuclear index is m_I + I, ascending from zero.
    pub amplitudes: Vec<f64>,
}

impl SpinHamiltonian {
    pub fn dimension(&self) -> usize {
        2 * (usize::from(self.twice_i) + 1)
    }

    fn diagonal(&self, index: usize, field_mt: f64) -> f64 {
        let m_i = (index / 2) as f64 - 0.5 * f64::from(self.twice_i);
        let m_s = (index % 2) as f64 - 0.5;
        self.coupling_mhz * m_i * m_s
            + field_mt * (self.electron_mhz_per_mt * m_s - self.nuclear_mhz_per_mt * m_i)
    }

    // (A/2) I₊S₋ connects electron-up index 2k+1 to electron-down index 2k+2.
    fn off_diagonal(&self, k: usize) -> f64 {
        0.5 * self.coupling_mhz * (((usize::from(self.twice_i) - k) * (k + 1)) as f64).sqrt()
    }

    /// Eigenstates in ascending m_F, then ascending energy within that block.
    /// This identifies branches consistently through crossings between different projections.
    /// Field and coefficients must be finite.
    pub fn levels(&self, field_mt: f64) -> Vec<SpinLevel> {
        let dimension = self.dimension();
        let twice_i = i16::from(self.twice_i);
        let pure = |index: usize, twice_m| {
            let mut amplitudes = vec![0.; dimension];
            amplitudes[index] = 1.;
            SpinLevel {
                twice_m,
                energy_mhz: self.diagonal(index, field_mt),
                amplitudes,
            }
        };
        let mut levels = Vec::with_capacity(dimension);
        levels.push(pure(0, -twice_i - 1));
        for k in 0..usize::from(self.twice_i) {
            let up = 2 * k + 1;
            let down = up + 1;
            let twice_m = 2 * k as i16 + 1 - twice_i;
            let a = self.diagonal(up, field_mt);
            let b = self.diagonal(down, field_mt);
            let coupling = self.off_diagonal(k);
            if coupling == 0. {
                let indices = if a <= b { [up, down] } else { [down, up] };
                levels.extend(indices.map(|i| pure(i, twice_m)));
                continue;
            }
            let mean = 0.5 * (a + b);
            let half_difference = 0.5 * (a - b);
            let radius = half_difference.hypot(coupling);
            let (sin, cos) = (0.5 * coupling.atan2(half_difference)).sin_cos();
            for (energy_mhz, x, y) in [(mean - radius, -sin, cos), (mean + radius, cos, sin)] {
                let mut amplitudes = vec![0.; dimension];
                amplitudes[up] = x;
                amplitudes[down] = y;
                levels.push(SpinLevel {
                    twice_m,
                    energy_mhz,
                    amplitudes,
                });
            }
        }
        levels.push(pure(dimension - 1, twice_i + 1));
        levels
    }

    /// Normalized expectation of H/h from the actual state. Accepts a product-basis
    /// vector or its qubit-padded encoding. Returns None for zero/invalid states or
    /// when more than 1e-10 of the probability occupies unused circuit addresses.
    pub fn expectation_mhz(&self, field_mt: f64, amplitudes: &[Complex32]) -> Option<f64> {
        let dimension = self.dimension();
        if amplitudes.len() != dimension && amplitudes.len() != dimension.next_power_of_two() {
            return None;
        }
        let probability = |a: &Complex32| f64::from(a.re).powi(2) + f64::from(a.im).powi(2);
        let (inside, padding) = amplitudes.split_at(dimension);
        let norm = inside.iter().map(probability).sum::<f64>();
        let leakage = padding.iter().map(probability).sum::<f64>();
        if !norm.is_finite()
            || norm <= 0.
            || !leakage.is_finite()
            || leakage > 1e-10 * (norm + leakage)
        {
            return None;
        }
        let mut sum = inside
            .iter()
            .enumerate()
            .map(|(i, a)| self.diagonal(i, field_mt) * probability(a))
            .sum::<f64>();
        for k in 0..usize::from(self.twice_i) {
            let a = inside[2 * k + 1];
            let b = inside[2 * k + 2];
            let coherence = f64::from(a.re) * f64::from(b.re) + f64::from(a.im) * f64::from(b.im);
            sum += 2. * self.off_diagonal(k) * coherence;
        }
        let result = sum / norm;
        result.is_finite().then_some(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model(twice_i: u8) -> SpinHamiltonian {
        SpinHamiltonian {
            twice_i,
            coupling_mhz: 10.,
            electron_mhz_per_mt: 28.,
            nuclear_mhz_per_mt: 0.04,
        }
    }

    #[test]
    fn zero_field_multiplets_have_expected_energies_and_degeneracies() {
        for twice_i in [1, 2, 5] {
            let model = model(twice_i);
            let i = f64::from(twice_i) / 2.;
            let low = -model.coupling_mhz * (i + 1.) / 2.;
            let high = model.coupling_mhz * i / 2.;
            let levels = model.levels(0.);
            assert_eq!(levels.len(), model.dimension());
            assert_eq!(
                levels
                    .iter()
                    .filter(|l| (l.energy_mhz - low).abs() < 1e-12)
                    .count(),
                usize::from(twice_i)
            );
            assert_eq!(
                levels
                    .iter()
                    .filter(|l| (l.energy_mhz - high).abs() < 1e-12)
                    .count(),
                usize::from(twice_i) + 2
            );
        }
    }

    #[test]
    fn field_sweep_agrees_with_breit_rabi_for_each_mixed_branch() {
        for twice_i in [1, 2, 3] {
            let h = model(twice_i);
            let i = f64::from(twice_i) / 2.;
            let delta = h.coupling_mhz * (i + 0.5);
            for field in [-50., -0.1, 0., 0.1, 50.] {
                let levels = h.levels(field);
                let x = (h.electron_mhz_per_mt + h.nuclear_mhz_per_mt) * field / delta;
                for (k, pair) in levels[1..levels.len() - 1].chunks_exact(2).enumerate() {
                    let m = -i + 0.5 + k as f64;
                    let root = (1. + 4. * m * x / (2. * i + 1.) + x * x).sqrt();
                    for (level, sign) in pair.iter().zip([-1., 1.]) {
                        assert_eq!(level.twice_m, (2. * m) as i16);
                        let expected = -h.coupling_mhz / 4. - h.nuclear_mhz_per_mt * m * field
                            + sign * delta * root / 2.;
                        assert!((level.energy_mhz - expected).abs() < 1e-10);
                    }
                }
                for (level, sign) in [(&levels[0], -1.), (levels.last().unwrap(), 1.)] {
                    let expected = h.coupling_mhz * i / 2.
                        + sign * field * (h.electron_mhz_per_mt / 2. - h.nuclear_mhz_per_mt * i);
                    assert!((level.energy_mhz - expected).abs() < 1e-10);
                }
                for level in levels {
                    let amps: Vec<_> = level
                        .amplitudes
                        .iter()
                        .map(|&a| Complex32::new(0., a as f32))
                        .collect();
                    assert!(
                        (h.expectation_mhz(field, &amps).unwrap() - level.energy_mhz).abs() < 1e-10
                    );
                }
            }
        }
    }

    #[test]
    fn uncoupled_and_negative_couplings_preserve_branch_order() {
        for twice_i in [0, 1, 2] {
            for coupling_mhz in [0., -10.] {
                let h = SpinHamiltonian {
                    coupling_mhz,
                    ..model(twice_i)
                };
                let levels = h.levels(-0.5);
                assert!(levels.windows(2).all(|w| w[0].twice_m < w[1].twice_m
                    || (w[0].twice_m == w[1].twice_m && w[0].energy_mhz <= w[1].energy_mhz)));
                for level in levels {
                    let amps: Vec<_> = level
                        .amplitudes
                        .iter()
                        .map(|&a| Complex32::new(a as f32, 0.))
                        .collect();
                    assert!(
                        (h.expectation_mhz(-0.5, &amps).unwrap() - level.energy_mhz).abs() < 1e-10
                    );
                    if coupling_mhz == 0. {
                        assert_eq!(level.amplitudes.iter().filter(|&&a| a != 0.).count(), 1);
                    }
                }
            }
        }
    }

    #[test]
    fn complex_readout_rejects_padding_and_preserves_coherence() {
        let h = model(2);
        let mut a = vec![Complex32::default(); 8];
        assert_eq!(h.expectation_mhz(0., &a), None);
        a[1].re = 1.;
        a[2].im = 1.;
        assert_eq!(h.expectation_mhz(0., &a), Some(-2.5));
        a[2] = a[1];
        let expected = -2.5 + 5. * 2_f64.sqrt();
        assert!((h.expectation_mhz(0., &a).unwrap() - expected).abs() < 1e-12);
        a[7].re = 0.01;
        assert_eq!(h.expectation_mhz(0., &a), None);
    }
}
