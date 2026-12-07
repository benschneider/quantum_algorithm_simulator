//! Full CI in a fixed spin-projection sector of the selected spatial orbitals.
use nalgebra::{linalg::SymmetricEigen, DMatrix, DVector};
use std::collections::BTreeMap;

#[derive(Debug)]
pub(super) struct Sector {
    pub(super) h: DMatrix<f64>,
    /// One determinant per matrix row. Alpha occupations occupy the low bits.
    pub(super) masks: Vec<usize>,
    pub(super) orbitals: usize,
    pub(super) electrons: usize,
    pub(super) ground_energy: f64,
    pub(super) amplitudes: Vec<f64>,
}

/// Fermion sign when inserting or removing a particle at `site`.
fn sign(mask: usize, site: usize) -> f64 {
    if (mask & ((1 << site) - 1)).count_ones().is_multiple_of(2) {
        1.0
    } else {
        -1.0
    }
}

/// S+ = Σ_p a†_(pα) a_(pβ), in alpha-then-beta creation-operator order.
fn spin_raises(orbitals: usize, mask: usize) -> impl Iterator<Item = (usize, f64)> {
    (0..orbitals).filter_map(move |p| {
        let (alpha, beta) = (1 << p, 1 << (orbitals + p));
        if mask & alpha != 0 || mask & beta == 0 {
            return None;
        }
        let hole = mask ^ beta;
        Some((hole | alpha, sign(mask, orbitals + p) * sign(hole, p)))
    })
}

/// Columns span the requested S eigenspace in the original M_s=0 determinant order.
/// S² = S- S+ here. Spin flips conserve which spatial orbitals are empty, singly,
/// or doubly occupied, so each occupation pattern can be diagonalized separately.
fn spin_basis(orbitals: usize, masks: &[usize], spin: usize) -> Result<DMatrix<f64>, String> {
    let mut occupations = BTreeMap::<_, Vec<usize>>::new();
    for (i, &mask) in masks.iter().enumerate() {
        let alpha = mask & ((1 << orbitals) - 1);
        let beta = mask >> orbitals;
        occupations
            .entry((alpha ^ beta, alpha & beta))
            .or_default()
            .push(i);
    }
    let target = (spin * (spin + 1)) as f64;
    let mut columns = Vec::new();
    for rows in occupations.values() {
        let mut raised = BTreeMap::<_, Vec<(usize, f64)>>::new();
        for (j, &row) in rows.iter().enumerate() {
            for (mask, phase) in spin_raises(orbitals, masks[row]) {
                raised.entry(mask).or_default().push((j, phase));
            }
        }
        let mut s2 = DMatrix::<f64>::zeros(rows.len(), rows.len());
        for sources in raised.values() {
            for &(i, si) in sources {
                for &(j, sj) in sources {
                    s2[(i, j)] += si * sj;
                }
            }
        }
        let eig = SymmetricEigen::try_new(s2, f64::EPSILON, 100 * rows.len())
            .ok_or("Spin-basis diagonalization did not converge.")?;
        for (j, &value) in eig.eigenvalues.iter().enumerate() {
            if (value - target).abs() < 1e-8 {
                let mut column = DVector::zeros(masks.len());
                for (i, &row) in rows.iter().enumerate() {
                    column[row] = eig.eigenvectors[(i, j)];
                }
                columns.push(column);
            }
        }
    }
    if columns.is_empty() {
        return Err("No determinants support the requested spin sector.".into());
    }
    Ok(DMatrix::from_columns(&columns))
}

impl Sector {
    /// Expectation for a normalized CI eigenstate, in units of ℏ².
    pub(super) fn spin_squared(&self) -> f64 {
        self.spin_squared_form(&self.amplitudes)
    }

    /// Unnormalized real quadratic form. Sum the forms for real and imaginary
    /// parts before dividing by the norm for a complex circuit state.
    pub(super) fn spin_squared_form(&self, amplitudes: &[f64]) -> f64 {
        assert_eq!(amplitudes.len(), self.masks.len());
        let mut raised = BTreeMap::<usize, f64>::new();
        for (&mask, &amp) in self.masks.iter().zip(amplitudes) {
            for (dest, phase) in spin_raises(self.orbitals, mask) {
                *raised.entry(dest).or_default() += phase * amp;
            }
        }
        raised.values().map(|x| x * x).sum()
    }

    pub(super) fn solve_spin(
        electrons: usize,
        orbitals: usize,
        h1: &DMatrix<f64>,
        eri: &[f64],
        constant: f64,
        spin: usize,
    ) -> Result<Self, String> {
        Self::solve_sector(electrons, orbitals, h1, eri, constant, Some(spin))
    }

    #[cfg(test)]
    pub(super) fn solve(
        electrons: usize,
        orbitals: usize,
        h1: &DMatrix<f64>,
        eri: &[f64],
        constant: f64,
    ) -> Result<Self, String> {
        Self::solve_sector(electrons, orbitals, h1, eri, constant, None)
    }

    fn solve_sector(
        electrons: usize,
        orbitals: usize,
        h1: &DMatrix<f64>,
        eri: &[f64],
        constant: f64,
        spin: Option<usize>,
    ) -> Result<Self, String> {
        if super::model::determinant_count(electrons, orbitals).is_none() {
            return Err("Unsupported active-space size for the dense determinant solver.".into());
        }
        if h1.shape() != (orbitals, orbitals) || eri.len() != orbitals.pow(4) {
            return Err("Invalid active-space integral dimensions.".into());
        }
        if spin.is_some_and(|s| s > electrons.min(2 * orbitals - electrons) / 2) {
            return Err("Spin sector is incompatible with this active space.".into());
        }
        if !constant.is_finite() || !h1.iter().chain(eri).all(|v| v.is_finite()) {
            return Err("Non-finite active-space integrals.".into());
        }
        let spins: Vec<usize> = (0..1usize << orbitals)
            .filter(|mask| mask.count_ones() as usize == electrons / 2)
            .collect();
        let masks: Vec<_> = spins
            .iter()
            .flat_map(|beta| spins.iter().map(move |alpha| (beta << orbitals) | alpha))
            .collect();
        // Both spins have the same ordered list of occupations. One small lookup
        // per spin suffices to locate a determinant in the alpha-fast row order.
        let mut spin_index = vec![usize::MAX; 1 << orbitals];
        for (row, &mask) in spins.iter().enumerate() {
            spin_index[mask] = row;
        }
        let alpha_bits = (1 << orbitals) - 1;
        let index = |mask: usize| {
            spin_index[mask >> orbitals] * spins.len() + spin_index[mask & alpha_bits]
        };

        let n = orbitals;
        // <ab|ij> in spin orbitals is (ai|bj) in the supplied chemist ordering.
        let coulomb = |a: usize, b: usize, i: usize, j: usize| {
            if a / n == i / n && b / n == j / n {
                eri[(((a % n) * n + i % n) * n + b % n) * n + j % n]
            } else {
                0.0
            }
        };
        let mut h = DMatrix::<f64>::zeros(masks.len(), masks.len());
        for (col, &mask) in masks.iter().enumerate() {
            h[(col, col)] += constant;
            for i in 0..2 * n {
                if mask & (1 << i) == 0 {
                    continue;
                }
                let without_i = mask ^ (1 << i);
                let si = sign(mask, i);
                for a in (i / n * n)..(i / n * n + n) {
                    if without_i & (1 << a) == 0 {
                        let row = index(without_i | (1 << a));
                        h[(row, col)] += si * sign(without_i, a) * h1[(a % n, i % n)];
                    }
                }
                // Ordered pairs absorb the 1/2 factor and use antisymmetrized
                // integrals. Apply a†_a a†_b a_j a_i from right to left.
                for j in (i + 1)..2 * n {
                    if without_i & (1 << j) == 0 {
                        continue;
                    }
                    let holes = without_i ^ (1 << j);
                    let sij = si * sign(without_i, j);
                    for b in 1..2 * n {
                        if holes & (1 << b) != 0 {
                            continue;
                        }
                        let with_b = holes | (1 << b);
                        let sb = sij * sign(holes, b);
                        for a in 0..b {
                            if with_b & (1 << a) != 0 {
                                continue;
                            }
                            let v = coulomb(a, b, i, j) - coulomb(a, b, j, i);
                            if v != 0.0 {
                                let row = index(with_b | (1 << a));
                                h[(row, col)] += sb * sign(with_b, a) * v;
                            }
                        }
                    }
                }
            }
        }

        let basis = spin.map(|s| spin_basis(orbitals, &masks, s)).transpose()?;
        let restricted = match &basis {
            Some(u) => u.transpose() * &h * u,
            None => h.clone(),
        };
        let solution = SymmetricEigen::try_new(restricted, f64::EPSILON, 100 * masks.len())
            .ok_or("Active-space diagonalization did not converge.")?;
        let lowest = solution.eigenvalues.imin();
        let ground_energy = solution.eigenvalues[lowest];
        let ground = solution.eigenvectors.column(lowest);
        let mut state = match basis {
            Some(u) => u * ground,
            None => ground.into_owned(),
        };
        if state[state.iamax()] < 0. {
            state *= -1.;
        }
        let residual = (&h * &state - &state * ground_energy).norm();
        if !ground_energy.is_finite() || !residual.is_finite() || residual > 1e-9 {
            return Err(format!(
                "Active-space ground-state residual is {residual:.3e} Eh."
            ));
        }
        Ok(Self {
            h,
            masks,
            electrons,
            orbitals,
            ground_energy,
            amplitudes: state.as_slice().to_vec(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_site_hubbard_dimer_has_analytic_ground_energy() {
        let hopping = 0.7_f64;
        let repulsion = 1.8_f64;
        let constant = 0.3;
        let h1 = DMatrix::from_row_slice(2, 2, &[0., -hopping, -hopping, 0.]);
        let mut eri = vec![0.; 16];
        eri[0] = repulsion;
        eri[15] = repulsion;
        let sector = Sector::solve(2, 2, &h1, &eri, constant).unwrap();
        assert_eq!(sector.masks, [5, 6, 9, 10]);
        let exact = constant + (repulsion - repulsion.hypot(4. * hopping)) / 2.;
        assert!((sector.ground_energy - exact).abs() < 1e-12);
        assert_eq!(sector.h[(1, 2)], 0.);
    }

    #[test]
    fn hubbard_singlet_and_triplet_are_independent_spin_eigenstates() {
        let h1 = DMatrix::from_row_slice(2, 2, &[0., -0.7, -0.7, 0.]);
        let mut eri = vec![0.; 16];
        eri[0] = 1.8;
        eri[15] = 1.8;
        let singlet = Sector::solve_spin(2, 2, &h1, &eri, 0.3, 0).unwrap();
        let triplet = Sector::solve_spin(2, 2, &h1, &eri, 0.3, 1).unwrap();
        assert!((singlet.ground_energy - (0.3 + (1.8 - 1.8_f64.hypot(2.8)) / 2.)).abs() < 1e-12);
        assert!((triplet.ground_energy - 0.3).abs() < 1e-12);
        assert!(singlet.spin_squared() < 1e-12);
        assert!((triplet.spin_squared() - 2.).abs() < 1e-12);
        // Equal populations on the open-shell configurations, opposite relative sign.
        assert_eq!(triplet.spin_squared_form(&[0., 1., 1., 0.]), 0.);
        assert_eq!(triplet.spin_squared_form(&[0., 1., -1., 0.]), 4.);
        assert!(Sector::solve_spin(2, 2, &h1, &eri, 0., 2).is_err());
    }

    #[test]
    fn exactly_degenerate_energies_still_resolve_every_allowed_spin() {
        let n = 4;
        let h1 = DMatrix::zeros(n, n);
        let eri = vec![0.; n.pow(4)];
        for spin in 0..=2 {
            let sector = Sector::solve_spin(4, n, &h1, &eri, 0., spin).unwrap();
            assert_eq!(sector.ground_energy, 0.);
            assert!((sector.spin_squared() - (spin * (spin + 1)) as f64).abs() < 1e-12);
        }
        // With six singly occupied orbitals, the septet has one M_s=0 state.
        let septet = Sector::solve_spin(
            6,
            6,
            &DMatrix::zeros(6, 6),
            &vec![0.; 6_usize.pow(4)],
            0.,
            3,
        )
        .unwrap();
        assert!((septet.spin_squared() - 12.).abs() < 1e-12);
        // Six electrons in four orbitals leave only two holes, limiting S to 1.
        assert!(Sector::solve_spin(6, n, &h1, &eri, 0., 2).is_err());
    }

    #[test]
    fn nearly_filled_twelve_orbital_space_resolves_a_one_level_spin_gap() {
        let n = 12;
        let h1 = DMatrix::from_diagonal(&DVector::from_iterator(n, (0..n).map(|i| i as f64)));
        let eri = vec![0.; n.pow(4)];
        // All but one level are doubly occupied. A triplet promotes one electron.
        for (spin, energy, s2) in [(0, 110., 0.), (1, 111., 2.)] {
            let sector = Sector::solve_spin(22, n, &h1, &eri, 0., spin).unwrap();
            assert_eq!(sector.masks.len(), 144);
            assert!((sector.ground_energy - energy).abs() < 1e-10);
            assert!((sector.spin_squared() - s2).abs() < 1e-10);
        }
        // At half filling the same basis would need 853,776 determinant rows.
        assert!(Sector::solve_spin(12, n, &h1, &eri, 0., 0).is_err());
    }

    #[test]
    fn same_spin_exchange_and_open_shell_determinants_are_included() {
        let n = 3;
        let h1 = DMatrix::zeros(n, n);
        let mut eri = vec![0.; n.pow(4)];
        // Integral symmetry partners for (01|01) = (10|10) = 0.25.
        for (p, q) in [(0, 1), (1, 0)] {
            for (r, s) in [(0, 1), (1, 0)] {
                eri[((p * n + q) * n + r) * n + s] = 0.25;
            }
        }
        let sector = Sector::solve(4, n, &h1, &eri, 0.).unwrap();
        assert_eq!(sector.masks.len(), 9);
        assert_eq!(sector.masks[0], 0b011_011);
        assert_eq!(sector.h[(0, 0)], -0.5);
        let idx = |mask| sector.masks.iter().position(|&m| m == mask).unwrap();
        assert_eq!(sector.h[(idx(0b101_101), idx(0b110_110))], 0.25);
        assert!((&sector.h - sector.h.transpose()).norm() < 1e-14);
    }
}
