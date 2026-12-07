//! Read observables from the circuit actually being stepped in the editor.
use super::MoleculeEnergy;
use egui::Ui;
use quantsim_core::{core::engine::QuantumState, hyperfine::SpinHamiltonian};

#[derive(Debug)]
pub(crate) enum EditorExperiment {
    Molecule(Box<MoleculeEnergy>),
    Spin(SpinContext),
    Deuteron(super::deuteron::PairSpin),
    MaxCut(crate::components::maxcut::Graph),
}

impl EditorExperiment {
    pub(crate) fn molecule(&self) -> Option<&MoleculeEnergy> {
        match self {
            Self::Molecule(molecule) => Some(molecule),
            Self::Spin(_) | Self::Deuteron(_) | Self::MaxCut(_) => None,
        }
    }

    pub(crate) fn title(&self) -> &'static str {
        match self {
            Self::Molecule(_) => "Chemistry",
            Self::Spin(_) => "Spin spectroscopy",
            Self::Deuteron(_) => "Proton–neutron spin",
            Self::MaxCut(_) => "Cut score",
        }
    }

    pub(crate) fn show_context(
        &self,
        ui: &mut Ui,
        step: usize,
        state: Option<&QuantumState>,
    ) -> bool {
        match self {
            Self::Molecule(molecule) => molecule.show_context(ui, step, state),
            Self::Spin(spin) => spin.show(ui, step, state),
            Self::Deuteron(pair) => pair.show_context(ui, step, state),
            Self::MaxCut(graph) => graph.show_context(ui, step, state),
        }
    }
}

#[derive(Debug)]
pub(crate) struct SpinContext {
    pub(super) model: SpinHamiltonian,
    pub(super) field_mt: f64,
    pub(super) isotope: &'static str,
    pub(super) twice_m: i16,
    pub(super) reference_mhz: f64,
}

impl SpinContext {
    fn show(&self, ui: &mut Ui, step: usize, state: Option<&QuantumState>) -> bool {
        ui.label(format!(
            "{} 1s · {:.3} mT · target mF = {:+}",
            self.isotope,
            self.field_mt,
            f64::from(self.twice_m) / 2.0
        ));
        ui.label(format!(
            "Selected level E/h   {:+.4} MHz",
            self.reference_mhz
        ));
        let Some(state) = state else {
            return ui.small_button("Calculate step energy").clicked();
        };
        let amplitudes = state.state_vector.as_slice();
        match self.model.expectation_mhz(self.field_mt, amplitudes) {
            Some(energy) => {
                ui.label(format!("Step {step} mean energy / h   {energy:+.4} MHz"));
            }
            None => {
                ui.label("The circuit state is outside the encoded spin basis.");
            }
        }
        ui.collapsing("Spin measurement probabilities", |ui| {
            egui::Grid::new("spin_measurements").show(ui, |ui| {
                ui.strong("Nuclear projection");
                ui.strong("Electron down");
                ui.strong("Electron up");
                ui.end_row();
                let (spin_pairs, _) = amplitudes.as_chunks::<2>();
                for (k, pair) in spin_pairs
                    .iter()
                    .take(self.model.dimension() / 2)
                    .enumerate()
                {
                    ui.label(format!(
                        "{:+}",
                        k as f64 - f64::from(self.model.twice_i) / 2.0
                    ));
                    for amp in pair {
                        ui.monospace(format!("{:.2}%", 100.0 * amp.norm_sqr()));
                    }
                    ui.end_row();
                }
            });
        });
        ui.weak("q0 encodes electron spin (0 down, 1 up). The higher bits encode nuclear spin projection in ascending order.");
        false
    }
}
