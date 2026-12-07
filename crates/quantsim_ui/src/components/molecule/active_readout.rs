//! Molecular observables in the circuit’s selected basis.
use super::{
    model::{Atom, Model, OrbitalGeometry, H},
    orbitals::{self, SectorSupport},
    sector::Sector,
    sector_circuit::Method,
};
use egui::Ui;
use quantsim_core::core::engine::QuantumState;
use std::sync::Arc;

#[derive(Debug)]
pub(super) struct DeterminantModel {
    pub atoms: Vec<Atom>,
    pub weights: Vec<Vec<f64>>,
    pub sector: Sector,
    pub addresses: Vec<usize>,
    pub method: Method,
    // Includes holes inside the register as well as padding at the end.
    pub(super) unused: Vec<usize>,
}

impl DeterminantModel {
    pub(super) fn new(
        atoms: Vec<Atom>,
        weights: Vec<Vec<f64>>,
        sector: Sector,
        addresses: Vec<usize>,
        method: Method,
    ) -> Result<Self, String> {
        if addresses.len() != sector.masks.len() {
            return Err("The circuit must encode every determinant.".into());
        }
        let mut used = vec![false; addresses.len().next_power_of_two()];
        for &address in &addresses {
            let slot = used
                .get_mut(address)
                .ok_or("Invalid determinant address.")?;
            if std::mem::replace(slot, true) {
                return Err("Two determinants share a circuit address.".into());
            }
        }
        let unused = used
            .iter()
            .enumerate()
            .filter_map(|(i, &used)| (!used).then_some(i))
            .collect();
        Ok(Self {
            atoms,
            weights,
            sector,
            addresses,
            method,
            unused,
        })
    }
}

#[derive(Debug)]
pub(super) enum MolecularOperator {
    Frontier { h: H, geometry: OrbitalGeometry },
    Determinants(Arc<DeterminantModel>),
}

impl MolecularOperator {
    pub(super) fn frontier(model: &Model) -> Self {
        Self::Frontier {
            h: model.h,
            geometry: model.orbital_geometry.clone(),
        }
    }

    pub(super) fn atoms(&self) -> &[Atom] {
        match self {
            Self::Frontier { geometry, .. } => &geometry.atoms,
            Self::Determinants(m) => &m.atoms,
        }
    }

    pub(super) fn encoding_description(&self, total: usize) -> String {
        match self {
            Self::Frontier { .. } => format!("STO-3G · 2 of {total} electrons are active. Each wire selects orbital 0 or 1 for one electron. Wire q0 carries spin α and q1 carries spin β."),
            Self::Determinants(model) => {
                let s = &model.sector;
                let encoding = match model.method {
                    Method::Packed => "The wires encode the configuration index.",
                    Method::SpinExchange => "The lower wires select a pair of spin configurations. The highest wire selects which one carries α spin.",
                };
                format!("STO-3G · {} of {total} electrons in {} active orbitals, with {} configurations. {encoding} Index 0 is the Hartree–Fock configuration.", s.electrons, s.orbitals, s.masks.len())
            }
        }
    }

    pub(super) fn show_orbitals(
        &self,
        ui: &mut Ui,
        selected: &mut Option<usize>,
        step: usize,
        state: Option<&QuantumState>,
    ) {
        match self {
            Self::Frontier { geometry, .. } => orbitals::show(ui, geometry, selected, step, state),
            Self::Determinants(m) => orbitals::show_sector(ui, m, selected, step, state),
        }
    }

    /// Electronic total spin in units of ħ², evaluated on the current circuit.
    pub(super) fn spin_squared(&self, state: &QuantumState) -> Option<f64> {
        match self {
            Self::Frontier { .. } => {
                let v = state.state_vector.as_slice();
                if state.num_qubits != 2 || v.len() != 4 {
                    return None;
                }
                let norm: f64 = v
                    .iter()
                    .map(|a| f64::from(a.re).powi(2) + f64::from(a.im).powi(2))
                    .sum();
                // The orbital-antisymmetric component has S=1 and eigenvalue 2.
                let re = f64::from(v[1].re) - f64::from(v[2].re);
                let im = f64::from(v[1].im) - f64::from(v[2].im);
                (norm.is_finite() && norm > 0.).then(|| (re * re + im * im) / norm)
            }
            Self::Determinants(m) => {
                let SectorSupport::Physical { norm } =
                    orbitals::sector_support(state, &m.addresses, &m.unused)
                else {
                    return None;
                };
                let real: Vec<_> = m
                    .addresses
                    .iter()
                    .map(|&i| f64::from(state.state_vector[i].re))
                    .collect();
                let imag: Vec<_> = m
                    .addresses
                    .iter()
                    .map(|&i| f64::from(state.state_vector[i].im))
                    .collect();
                Some((m.sector.spin_squared_form(&real) + m.sector.spin_squared_form(&imag)) / norm)
            }
        }
    }

    pub(super) fn expectation(&self, state: &QuantumState) -> Option<f64> {
        match self {
            Self::Frontier { h, .. } => {
                if state.num_qubits != 2 || state.state_vector.len() != 4 {
                    return None;
                }
                let real = nalgebra::Vector4::from_fn(|i, _| f64::from(state.state_vector[i].re));
                let imag = nalgebra::Vector4::from_fn(|i, _| f64::from(state.state_vector[i].im));
                let norm = real.norm_squared() + imag.norm_squared();
                (norm.is_finite() && norm > 0.)
                    .then(|| (real.dot(&(h * real)) + imag.dot(&(h * imag))) / norm)
            }
            Self::Determinants(m) => {
                let h = &m.sector.h;
                let SectorSupport::Physical { norm } =
                    orbitals::sector_support(state, &m.addresses, &m.unused)
                else {
                    return None;
                };
                // The Hamiltonian is real symmetric. Walk each upper triangle
                // column once and retain coherences between complex amplitudes.
                let mut energy = 0.;
                for (j, &address) in m.addresses.iter().enumerate() {
                    let amp = state.state_vector[address];
                    let (re, im) = (f64::from(amp.re), f64::from(amp.im));
                    energy += h[(j, j)] * (re * re + im * im);
                    for (i, &other) in m.addresses[..j].iter().enumerate() {
                        let b = state.state_vector[other];
                        energy += 2. * h[(i, j)] * (re * f64::from(b.re) + im * f64::from(b.im));
                    }
                }
                Some(energy / norm)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::{Complex, DMatrix};

    #[test]
    fn encoded_energy_includes_complex_coherences_and_detects_an_interior_hole() {
        // Determinants A,B,C have register addresses 3,0,2; address 1 is unused.
        let sector = Sector {
            h: DMatrix::from_row_slice(3, 3, &[2., 3., 0., 3., -1., 0., 0., 0., 11.]),
            masks: vec![0b0101, 0b0110, 0b1010],
            orbitals: 2,
            electrons: 2,
            ground_energy: 0.,
            amplitudes: vec![1., 0., 0.],
        };
        let model =
            DeterminantModel::new(vec![], vec![], sector, vec![3, 0, 2], Method::SpinExchange)
                .unwrap();
        assert_eq!(model.unused, [1]);
        let operator = MolecularOperator::Determinants(Arc::new(model));
        let mut state = QuantumState::new(2);
        state.state_vector[3] = Complex::new(1., 2.);
        state.state_vector[0] = Complex::new(-1., 3.);
        // Norm 15; the real part of conj(A)*B is 5.
        assert_eq!(operator.expectation(&state), Some(2.));
        state.state_vector[1].im = 1.;
        assert_eq!(operator.expectation(&state), None);
    }
}
