//! The guided scan and free placement both export through the circuit editor.
use super::{
    active_readout::{DeterminantModel, MolecularOperator},
    sector::Sector,
    sector_circuit,
};
use super::{
    builder::Builder, model, open_in_editor, primary, show_hamiltonian, MoleculeEnergy, WaterLesson,
};
use egui::Ui;
use quantsim_core::circuit::Circuit;
use std::sync::Arc;

#[derive(Debug, Default, Clone, Copy, PartialEq)]
enum Mode {
    #[default]
    Builder,
    Water,
    SpinStretch,
    Hyperfine,
    Deuteron,
    MaxCut,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct ActiveSpace {
    electrons: usize,
    orbitals: usize,
}
impl Default for ActiveSpace {
    fn default() -> Self {
        Self {
            electrons: 2,
            orbitals: 2,
        }
    }
}
impl ActiveSpace {
    fn label(self) -> String {
        let count = model::determinant_count(self.electrons, self.orbitals)
            .expect("the selector only displays supported active spaces");
        let qubits = count.next_power_of_two().ilog2();
        format!("{} electrons · {} orbitals · {qubits} qubits", self.electrons, self.orbitals)
    }
}

#[derive(Debug)]
enum GeneratedModel {
    Frontier(Box<model::Model>),
    Determinants(Arc<DeterminantModel>),
}
#[derive(Debug)]
struct Generated {
    model: GeneratedModel,
    circuit: Circuit,
    energy: f64,
    spin_squared: f64,
}

#[derive(Debug, Default)]
pub(crate) struct Lesson {
    mode: Mode,
    pub(super) water: WaterLesson,
    spin_scan: super::spin_scan::SpinScan,
    hyperfine: Option<super::hyperfine::HyperfineLesson>,
    deuteron: Option<super::deuteron::DeuteronLesson>,
    maxcut: Option<crate::components::maxcut::Lesson>,
    builder: Builder,
    space: ActiveSpace,
    spin: usize,
    matrix_entry: [usize; 2],
    generated: Option<Generated>,
    // The formula includes charge and is independent of placement order.
    last_solution: Option<(String, ActiveSpace, usize, f64)>,
    geometry_energy_change: Option<f64>,
    error: Option<String>,
    view: usize,
    term: usize,
    confirm: bool,
}

impl Lesson {
    pub(crate) fn show(&mut self, ui: &mut Ui) -> bool {
        ui.horizontal_wrapped(|ui| {
            let previous = self.mode;
            ui.selectable_value(&mut self.mode, Mode::Builder, "Build a molecule");
            ui.selectable_value(&mut self.mode, Mode::Water, "Water stretch");
            ui.selectable_value(&mut self.mode, Mode::SpinStretch, "H₂ spin stretch");
            ui.selectable_value(&mut self.mode, Mode::Hyperfine, "Hyperfine");
            ui.selectable_value(&mut self.mode, Mode::Deuteron, "Deuteron");
            ui.selectable_value(&mut self.mode, Mode::MaxCut, "Max-Cut");
            ui.weak("Under construction");
            if self.mode != previous {
                if let Some(lab) = &mut self.deuteron {
                    lab.reset_confirmation();
                }
                self.confirm = false;
                self.water.confirm = false;
                if let Some(lab) = &mut self.hyperfine {
                    lab.reset_confirmation();
                }
            }
        });
        if self.mode == Mode::MaxCut {
            return self
                .maxcut
                .get_or_insert_with(Default::default)
                .show(ui, &mut self.confirm);
        }
        if self.mode == Mode::Deuteron {
            return self.deuteron.get_or_insert_with(Default::default).show(ui);
        }
        if self.mode == Mode::Hyperfine {
            return self.hyperfine.get_or_insert_with(Default::default).show(ui);
        }
        if self.mode == Mode::Water {
            return self.water.show(ui);
        }
        if self.mode == Mode::SpinStretch {
            self.spin_scan.show(ui);
            return false;
        }
        ui.add_space(6.);
        if ui.available_width() >= 690. {
            ui.columns(2, |cols| {
                self.geometry(&mut cols[0]);
                self.inspector(&mut cols[1])
            })
        } else {
            self.geometry(ui);
            self.inspector(ui)
        }
    }

    fn geometry(&mut self, ui: &mut Ui) {
        if self.builder.show(ui) {
            self.generated = None;
            self.error = None;
            self.confirm = false;
        }
    }

    fn generate(&mut self) {
        self.confirm = false;
        match self.build() {
            Ok(result) => {
                let formula = self.builder.title();
                self.geometry_energy_change = self
                    .last_solution
                    .as_ref()
                    .filter(|(previous, space, spin, _)| {
                        *previous == formula && *space == self.space && *spin == self.spin
                    })
                    .map(|(_, _, _, previous)| result.energy - previous);
                self.last_solution = Some((formula, self.space, self.spin, result.energy));
                self.generated = Some(result);
                self.error = None;
            }
            Err(error) => {
                self.generated = None;
                self.error = Some(error);
            }
        }
        self.matrix_entry = [0; 2];
    }

    fn build(&self) -> Result<Generated, String> {
        let atoms = &self.builder.atoms;
        let charge = self.builder.charge;
        if self.space == ActiveSpace::default() {
            let model = model::generate_geometry(atoms, charge)?;
            let (circuit, energy, spin_squared) = model::frontier_preparation(&model, self.spin)?;
            return Ok(Generated {
                model: GeneratedModel::Frontier(Box::new(model)),
                circuit,
                energy,
                spin_squared,
            });
        }
        let ActiveSpace {
            electrons,
            orbitals,
        } = self.space;
        let ints = model::active_integrals(atoms, charge, electrons, orbitals)?;
        let sector = Sector::solve_spin(
            electrons,
            orbitals,
            &ints.h1,
            &ints.eri,
            ints.constant,
            self.spin,
        )?;
        let energy = sector.ground_energy;
        let spin_squared = sector.spin_squared();
        let preparation = sector_circuit::preparation(&sector.amplitudes)?;
        let model = DeterminantModel::new(
            atoms.clone(),
            ints.weights,
            sector,
            preparation.addresses,
            preparation.method,
        )?;
        Ok(Generated {
            model: GeneratedModel::Determinants(Arc::new(model)),
            circuit: preparation.circuit,
            energy,
            spin_squared,
        })
    }

    fn inspector(&mut self, ui: &mut Ui) -> bool {
        ui.group(|ui| {
            ui.set_min_width(ui.available_width());
            ui.heading(self.builder.title());
            let atoms = &self.builder.atoms;
            let (orbitals, electrons) = match model::model_size(atoms, self.builder.charge) {
                Ok(size) => size,
                Err(reason) => {
                    ui.label(reason);
                    return false;
                }
            };
            ui.label(format!("{} atoms · {electrons} electrons · {orbitals} STO-3G orbitals", atoms.len()));
            let old = (self.space, self.spin);
            if !model::valid_active_space(electrons, orbitals, self.space.electrons, self.space.orbitals) {
                self.space = ActiveSpace::default();
            }
            ui.horizontal_wrapped(|ui| {
                ui.label("Active space");
                egui::ComboBox::from_id_salt("molecule_active_space")
                    .selected_text(self.space.label()).show_ui(ui, |ui| {
                        for m in 2..=orbitals {
                            for e in (2..2*m).step_by(2) {
                                if model::valid_active_space(electrons, orbitals, e, m) {
                                    let space = ActiveSpace { electrons: e, orbitals: m };
                                    ui.selectable_value(&mut self.space, space, space.label());
                                }
                            }
                        }
                    }).response.on_hover_text(format!(
                        "The qubits encode electron configurations. The interactive solver supports up to {} configurations.",
                        model::MAX_DETERMINANTS
                    ));
            });
            let max_spin = self.space.electrons.min(2 * self.space.orbitals - self.space.electrons) / 2;
            if self.spin > max_spin {
                self.spin = 0;
            }
            ui.horizontal_wrapped(|ui| {
                ui.label("Electronic spin");
                egui::ComboBox::from_id_salt("molecule_spin")
                    .selected_text(format!("{} (S = {})", super::spin_label(self.spin), self.spin))
                    .show_ui(ui, |ui| {
                        for spin in 0..=max_spin {
                            ui.selectable_value(&mut self.spin, spin, format!("{} (S = {spin})", super::spin_label(spin)));
                        }
                    });
            });
            if old != (self.space, self.spin) {
                self.generated = None;
                self.confirm = false;
                self.error = None;
            }
            let frozen = electrons - self.space.electrons;
            if frozen > 0 {
                ui.label(format!("{frozen} electrons stay in the lowest filled orbitals."));
            } else if self.space.orbitals == orbitals {
                ui.label("All electrons and all STO-3G orbitals are active.");
            }
            if self.generated.is_none() && primary(ui, "Generate Hamiltonian") {
                self.generate();
            }
            if let Some(message) = &self.error {
                ui.colored_label(ui.visuals().error_fg_color, message);
            }
            let Some(result) = &self.generated else { return false };
            ui.separator();
            match &result.model {
                GeneratedModel::Frontier(m) => show_hamiltonian(ui, m, &mut self.view, &mut self.term),
                GeneratedModel::Determinants(m) => {
                    let s = &m.sector;
                    let dimension = s.masks.len();
                    ui.heading("Determinant Hamiltonian");
                    ui.label(format!("{dimension} × {dimension} matrix · {} α and {} β electrons", s.electrons / 2, s.electrons / 2));
                    ui.horizontal_wrapped(|ui| {
                        for (field, label) in self.matrix_entry.iter_mut().zip(["Row", "Column"]) {
                            ui.label(label);
                            ui.add(egui::DragValue::new(field).range(0..=dimension-1));
                        }
                        let [i, j] = self.matrix_entry;
                        ui.monospace(format!("{:+.8} Eh", s.h[(i,j)]));
                    });
                    let [i, j] = self.matrix_entry;
                    let width = result.circuit.num_qubits;
                    ui.weak(format!("Circuit addresses   row {:0width$b} · column {:0width$b}", m.addresses[i], m.addresses[j]));
                    let method = match m.method {
                        sector_circuit::Method::Packed => "Pruned determinant tree",
                        sector_circuit::Method::SpinExchange => "Shared spin-exchange pairs",
                    };
                    ui.label(format!("Automatic preparation · {method}"));
                }
            }
            ui.separator();
            ui.label(format!("Solved active-space energy   {:.6} Eh", result.energy));
            ui.label(format!("Mean S²   {:.6} ħ²", result.spin_squared))
                .on_hover_text("For a pure electronic spin sector the mean is S(S + 1) in units of ħ².");
            if let Some(delta) = self.geometry_energy_change {
                ui.label(format!("Change from previous geometry   {:+.4} eV", delta * model::EV))
                    .on_hover_text("Energy change for the same composition, charge, active space and spin sector, including nuclear repulsion.");
            }
            ui.label(format!("{} gates on {} qubits prepare the calculated state. Open the circuit to step through or edit the gates.", result.circuit.steps.iter().flatten().count(), result.circuit.num_qubits));
            open_in_editor(ui, &mut self.confirm)
        }).inner
    }

    pub(crate) fn editor_preparation(
        &self,
        water_only: bool,
    ) -> Option<(&Circuit, usize, super::EditorExperiment)> {
        if self.mode == Mode::MaxCut && !water_only {
            let (circuit, graph) = self.maxcut.as_ref()?.preparation();
            return Some((circuit, 0, super::EditorExperiment::MaxCut(graph)));
        }
        if self.mode == Mode::Deuteron && !water_only {
            let (circuit, pair) = self.deuteron.as_ref()?.preparation();
            return Some((circuit, 0, super::EditorExperiment::Deuteron(pair)));
        }
        if self.mode == Mode::Hyperfine && !water_only {
            let (circuit, spin) = self.hyperfine.as_ref()?.preparation();
            return Some((circuit, 0, super::EditorExperiment::Spin(spin)));
        }
        let preparation = if water_only {
            self.water.preparation()
        } else {
            self.preparation()
        };
        preparation.map(|(circuit, step, energy)| {
            (
                circuit,
                step,
                super::EditorExperiment::Molecule(Box::new(energy)),
            )
        })
    }

    pub(crate) fn preparation(&self) -> Option<(&Circuit, usize, MoleculeEnergy)> {
        if self.mode == Mode::Water {
            return self.water.preparation();
        }
        let result = self.generated.as_ref()?;
        let operator = match &result.model {
            GeneratedModel::Frontier(m) => MolecularOperator::frontier(m),
            GeneratedModel::Determinants(m) => MolecularOperator::Determinants(Arc::clone(m)),
        };
        let atoms = operator.atoms();
        let electrons =
            atoms.iter().map(|a| a.element.charge() as i32).sum::<i32>() - self.builder.charge;
        let positions = atoms
            .iter()
            .map(|a| format!("{} ({:.2}, {:.2})", a.element.symbol(), a.xy[0], a.xy[1]))
            .collect::<Vec<_>>()
            .join(" · ");
        Some((
            &result.circuit,
            0,
            MoleculeEnergy {
                title: self.builder.title(),
                geometry: format!("Positions (Å)   {positions}"),
                operator,
                selected_atom: Some(0),
                electrons: electrons as usize,
                spin: self.spin,
                reference: result.energy,
            },
        ))
    }
}

#[cfg(test)]
#[path = "workspace/wider_tests.rs"]
mod wider_tests;

#[cfg(test)]
mod tests {
    use crate::state::ui_state::LayoutView;
    use crate::{messages::Message, state::ui_state::CentralPanelTab, QCSimApp};
    use egui::{Event, PointerButton, Pos2, Shape};

    #[test]
    fn maxcut_editor_reads_the_current_gate_step_and_edited_circuit() {
        use quantsim_core::types::Gate;
        let mut app = QCSimApp::default();
        let lesson = &mut app.state.ui_state.molecule;
        lesson.mode = super::Mode::MaxCut;
        lesson.maxcut = Some(Default::default());
        app.handle_message(Message::EditMoleculeCircuit);
        assert_eq!(
            app.state.ui_state.active_central_tab,
            CentralPanelTab::Circuit
        );
        let score = |app: &QCSimApp| {
            let Some(super::super::EditorExperiment::MaxCut(graph)) =
                &app.state.ui_state.experiment
            else {
                panic!("missing Max-Cut context");
            };
            graph
                .readout(app.state.simulation_state.quantum_state.as_ref().unwrap())
                .unwrap()
                .expected_cut
        };
        let end = app.state.circuit_state.circuit.steps.len();
        for (step, expected) in [(0, 0.), (1, 2.), (end, 3.)] {
            app.handle_message(Message::SelectTimestep(step));
            assert!((score(&app) - expected).abs() < 1e-6);
        }
        app.handle_message(Message::ChangeTimesteps(end + 1));
        app.handle_message(Message::PlaceGate(Gate::X, 0, end));
        app.handle_message(Message::SelectTimestep(end + 1));
        assert!((score(&app) - 2.).abs() < 1e-6);
    }

    #[test]
    fn triplet_selection_exports_a_spin_sensitive_circuit() {
        use quantsim_core::types::Gate;
        let mut app = QCSimApp::default();
        let lesson = &mut app.state.ui_state.molecule;
        lesson.generate();
        let singlet = lesson.generated.as_ref().unwrap().energy;
        lesson.spin = 1;
        lesson.generate();
        let result = lesson.generated.as_ref().unwrap();
        assert!((result.energy - singlet - 0.606510477487044).abs() < 1e-9);
        assert!(lesson.geometry_energy_change.is_none());
        let steps = result.circuit.steps.len();
        app.handle_message(Message::EditMoleculeCircuit);
        let s2 = |app: &QCSimApp| {
            let model = app
                .state
                .ui_state
                .experiment
                .as_ref()
                .unwrap()
                .molecule()
                .unwrap();
            assert_eq!(model.spin, 1);
            model
                .operator
                .spin_squared(app.state.simulation_state.quantum_state.as_ref().unwrap())
                .unwrap()
        };
        app.handle_message(Message::SelectTimestep(steps));
        assert!((s2(&app) - 2.).abs() < 1e-6);
        // A relative phase of i leaves half the population in each spin sector.
        app.handle_message(Message::ChangeTimesteps(steps + 1));
        app.handle_message(Message::PlaceGate(Gate::SqrtZ, 0, steps));
        app.handle_message(Message::SelectTimestep(steps + 1));
        assert!((s2(&app) - 1.).abs() < 1e-6);
    }

    #[test]
    fn deuteron_editor_steps_and_phase_edits_update_the_spin_channel() {
        use super::super::{deuteron::spin_probabilities, EditorExperiment};
        use quantsim_core::types::Gate;
        let mut app = QCSimApp::default();
        let lab = &mut app.state.ui_state.molecule;
        lab.mode = super::Mode::Deuteron;
        lab.deuteron = Some(Default::default());
        app.handle_message(Message::EditMoleculeCircuit);
        assert_eq!(
            app.state.ui_state.active_central_tab,
            CentralPanelTab::Circuit
        );
        assert!(matches!(
            app.state.ui_state.experiment,
            Some(EditorExperiment::Deuteron(_))
        ));
        let singlet = |app: &QCSimApp| {
            spin_probabilities(app.state.simulation_state.quantum_state.as_ref().unwrap()).unwrap()
                [3]
        };
        for (step, expected) in [0.0, 0.5, 0.25, 0.0].into_iter().enumerate() {
            app.handle_message(Message::SelectTimestep(step));
            assert!((singlet(&app) - expected).abs() < 1e-6);
        }
        app.handle_message(Message::ChangeTimesteps(4));
        app.handle_message(Message::PlaceGate(Gate::Z, 1, 3));
        app.handle_message(Message::SelectTimestep(4));
        assert!((singlet(&app) - 1.).abs() < 1e-6);
        app.handle_message(Message::DeleteGate(1, 3));
        assert!(singlet(&app) < 1e-6);
    }

    #[test]
    fn hyperfine_export_replays_in_editor_and_edits_refresh_the_readout() {
        let mut app = QCSimApp::default();
        let lab = &mut app.state.ui_state.molecule;
        lab.mode = super::Mode::Hyperfine;
        lab.hyperfine = Some(Default::default());
        app.handle_message(Message::EditMoleculeCircuit);
        assert_eq!(
            app.state.ui_state.active_central_tab,
            CentralPanelTab::Circuit
        );
        let steps = app.state.circuit_state.circuit.steps.len();
        assert!(steps > 1);
        let readout = |app: &QCSimApp| {
            let Some(super::super::EditorExperiment::Spin(spin)) = &app.state.ui_state.experiment
            else {
                panic!("missing spin context")
            };
            let state = app.state.simulation_state.quantum_state.as_ref().unwrap();
            spin.model
                .expectation_mhz(spin.field_mt, state.state_vector.as_slice())
                .unwrap()
        };
        let initial = readout(&app);
        for step in 1..=steps {
            app.handle_message(Message::SelectTimestep(step));
            assert_eq!(app.state.ui_state.current_timestep, step);
            assert!(readout(&app).is_finite());
        }
        let Some(super::super::EditorExperiment::Spin(spin)) = &app.state.ui_state.experiment
        else {
            unreachable!()
        };
        assert!((readout(&app) - spin.reference_mhz).abs() < 1e-6);
        assert!((readout(&app) - initial).abs() > 1.);
        // Remove the preparation through the public gate-edit handler while parked at the end.
        for col in 0..steps {
            let row = app.state.circuit_state.circuit.steps[col][0].qubits[0] as usize;
            app.handle_message(Message::DeleteGate(row, col));
        }
        assert!((initial - readout(&app)).abs() < 1e-6);
        app.handle_message(Message::LoadTemplate("bell.json".into()));
        assert!(app.state.ui_state.experiment.is_none());
    }

    #[test]
    fn h6_editor_energies_match_pyscf_at_two_geometries() {
        use super::{ActiveSpace, Builder, MolecularOperator};

        let planar = [
            [-0.37, 0.],
            [0.37, 0.],
            [-1.47, -0.23],
            [-0.77, -0.60],
            [-0.10, -0.54],
            [0.43, -0.25],
        ];
        for (name, references, rhf) in [
            (
                "chain",
                [-3.154244915934, -3.191849271220, -3.236066279892],
                -3.135532213966,
            ),
            (
                "planar",
                [-1.234722904456, -1.265214101861, -1.283527908943],
                -1.222007675715,
            ),
        ] {
            let mut app = QCSimApp::default();
            let mut builder = Builder::hydrogen_chain();
            if name == "planar" {
                for (atom, xy) in builder.atoms.iter_mut().zip(planar) {
                    atom.xy = xy;
                }
            }
            app.state.ui_state.molecule.builder = builder;
            for (count, expected) in [2, 4, 6].into_iter().zip(references) {
                let lesson = &mut app.state.ui_state.molecule;
                lesson.space = ActiveSpace {
                    electrons: count,
                    orbitals: count,
                };
                lesson.generate();
                assert!(lesson.error.is_none(), "{:?}", lesson.error);
                app.handle_message(Message::EditMoleculeCircuit);
                let read = |app: &QCSimApp| {
                    app.state
                        .ui_state
                        .experiment
                        .as_ref()
                        .and_then(|e| e.molecule())
                        .unwrap()
                        .expectation(app.state.simulation_state.quantum_state.as_ref().unwrap())
                };
                assert_eq!(
                    app.state.ui_state.active_central_tab,
                    CentralPanelTab::Circuit
                );
                assert!((read(&app).unwrap() - rhf).abs() < 1e-7);
                let steps = app.state.circuit_state.circuit.steps.len();
                for step in [1, steps / 2, steps] {
                    app.handle_message(Message::SelectTimestep(step));
                    assert!(app.state.ui_state.error_message.is_none());
                    assert_eq!(app.state.ui_state.current_timestep, step);
                }
                let final_energy = read(&app).unwrap();
                eprintln!(
                    "{name} CAS({count},{count}) editor {final_energy:.12} Eh, {} steps",
                    steps
                );
                assert!(
                    (final_energy - expected).abs() < 1e-7,
                    "{name} CAS({count},{count}) {final_energy} vs {expected}"
                );
                if count == 6 {
                    let Some(energy) = app
                        .state
                        .ui_state
                        .experiment
                        .as_ref()
                        .and_then(|e| e.molecule())
                    else {
                        unreachable!()
                    };
                    let MolecularOperator::Determinants(m) = &energy.operator else {
                        panic!("expected full determinant basis")
                    };
                    assert_eq!(m.sector.masks.len(), 400);
                    assert_eq!(app.state.circuit_state.circuit.num_qubits, 9);
                    assert_eq!(m.method, super::sector_circuit::Method::SpinExchange);
                    assert!(steps <= 455, "H₆ automatic preparation used {steps} gates");
                    let state = app.state.simulation_state.quantum_state.as_ref().unwrap();
                    let phase = m
                        .addresses
                        .iter()
                        .zip(&m.sector.amplitudes)
                        .map(|(&address, &v)| f64::from(state.state_vector[address].re) * v)
                        .sum::<f64>()
                        .signum();
                    for (&address, &reference) in m.addresses.iter().zip(&m.sector.amplitudes) {
                        let amp = state.state_vector[address];
                        assert!(
                            (f64::from(amp.re) * phase - reference).hypot(f64::from(amp.im)) < 2e-6
                        );
                    }
                    let mut padded = quantsim_core::core::engine::QuantumState::new(9);
                    padded.state_vector.swap_rows(0, 511);
                    assert!(energy.expectation(&padded).is_none());
                }
            }
        }
    }

    #[test]
    fn moving_atoms_compares_like_systems_and_recovers_the_fragment_energy() {
        use super::{model::Element, ActiveSpace, Builder, Lesson};

        let mut lesson = Lesson {
            builder: Builder::hydrogen_chain(),
            space: ActiveSpace {
                electrons: 6,
                orbitals: 6,
            },
            ..Lesson::default()
        };
        let bond = 0.7414;
        let mut previous = None;
        // PySCF STO-3G full CI, including nuclear repulsion for every geometry.
        for (short, gap, expected) in [
            (1.0, 1.0, -3.236066279892),
            (bond, (5.0 - 3.0 * bond) / 2.0, -3.382046877093),
            (bond, 2.0, -3.408398960946),
            (bond, 4.0, -3.411807470769),
            (bond, 8.0, -3.411810060094),
        ] {
            for (i, atom) in lesson.builder.atoms.iter_mut().enumerate() {
                atom.xy[0] = (i / 2) as f64 * (short + gap) + (i % 2) as f64 * short;
            }
            lesson.generate();
            let energy = lesson.generated.as_ref().expect("six-atom solve").energy;
            assert!(
                (energy - expected).abs() < 1e-7,
                "{gap}: {energy} vs {expected}"
            );
            assert_eq!(
                lesson.geometry_energy_change,
                previous.map(|e: f64| energy - e)
            );
            previous = Some(energy);
        }
        lesson.builder = Builder::default();
        lesson.builder.atoms[1].xy[0] = lesson.builder.atoms[0].xy[0] + bond;
        lesson.space = ActiveSpace::default();
        lesson.generate();
        let pair = lesson.generated.as_ref().unwrap().energy;
        assert!((pair - (-1.137270174661)).abs() < 1e-7);
        assert!((previous.unwrap() - 3.0 * pair).abs() < 1e-6);
        assert_eq!(lesson.geometry_energy_change, None);

        lesson.builder.atoms[0].element = Element::Li;
        lesson.builder.atoms[1].xy[0] = lesson.builder.atoms[0].xy[0] + 1.6;
        lesson.space = ActiveSpace {
            electrons: 4,
            orbitals: 4,
        };
        lesson.generate();
        let lih = lesson.generated.as_ref().unwrap();
        assert!(
            (lih.energy - (-7.863061095484)).abs() < 1e-7,
            "{}",
            lih.energy
        );
        let (circuit, _, readout) = lesson.preparation().unwrap();
        let replay = circuit.run_readout_prefix(circuit.steps.len());
        assert!(replay.diagnostics.is_empty());
        let state = quantsim_core::core::engine::QuantumState::from_evolved_vector(
            circuit.num_qubits,
            replay.final_state_vector.unwrap(),
        )
        .unwrap();
        assert!((readout.expectation(&state).unwrap() + 7.863061095484).abs() < 1e-7);
        assert_eq!(lesson.geometry_energy_change, None);
        lesson.space = ActiveSpace::default();
        lesson.generate();
        assert!(lesson.generated.is_some());
        assert_eq!(lesson.geometry_energy_change, None);
    }

    #[test]
    fn adding_a_third_atom_updates_the_model_and_export() {
        use super::model::{Atom, Element};
        let mut app = QCSimApp::default();
        let lesson = &mut app.state.ui_state.molecule;
        lesson.builder.atoms.push(Atom {
            element: Element::H,
            xy: [0., 0.8],
        });
        let ctx = egui::Context::default();
        let frame = ctx.run(Default::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                lesson.inspector(ui);
            });
        });
        let labels: Vec<_> = frame
            .shapes
            .iter()
            .filter_map(|shape| match &shape.shape {
                Shape::Text(text) => Some(text.galley.text()),
                _ => None,
            })
            .collect();
        assert!(labels
            .iter()
            .any(|s| s.contains("3 electrons at charge +0")));
        assert!(!labels.contains(&"Generate Hamiltonian"));

        // An explicitly chosen charge gives H3+ two electrons on three nuclei.
        lesson.builder.charge = 1;
        lesson.generate();
        let (circuit, _, ion) = lesson.preparation().unwrap();
        assert_eq!(ion.electrons, 2);
        assert_eq!(ion.operator.atoms().len(), 3);
        assert_eq!(circuit.num_qubits, 2);

        // Neutral H2O uses ten electrons to construct the orbital model.
        lesson.builder.atoms = vec![
            Atom {
                element: Element::O,
                xy: [0., 0.],
            },
            Atom {
                element: Element::H,
                xy: [0.98, 0.],
            },
            Atom {
                element: Element::H,
                xy: [-0.23, 0.93],
            },
        ];
        lesson.builder.charge = 0;
        lesson.generate();
        app.handle_message(Message::EditMoleculeCircuit);
        app.handle_message(Message::SelectTimestep(5));
        let water = app
            .state
            .ui_state
            .experiment
            .as_ref()
            .and_then(|e| e.molecule())
            .unwrap();
        assert_eq!(water.operator.atoms().len(), 3);
        assert_eq!(water.electrons, 10);
        let energy = water
            .expectation(app.state.simulation_state.quantum_state.as_ref().unwrap())
            .unwrap();
        assert!((energy + 74.96538362312172).abs() < 1e-7);
    }

    #[test]
    fn placed_geometry_to_editable_circuit_and_back() {
        let mut app = QCSimApp::default();
        let ctx = egui::Context::default();
        let render = |app: &mut QCSimApp, events: Vec<Event>| {
            let mut open = false;
            let frame = ctx.run(
                egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        Pos2::ZERO,
                        egui::vec2(1100., 800.),
                    )),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        open = app.state.ui_state.molecule.show(ui);
                    });
                },
            );
            if open {
                app.handle_message(Message::EditMoleculeCircuit);
            }
            frame
                .shapes
                .into_iter()
                .filter_map(|s| match s.shape {
                    Shape::Text(t) => {
                        Some((t.galley.text().to_owned(), t.pos + t.galley.size() * 0.5))
                    }
                    _ => None,
                })
                .collect::<Vec<_>>()
        };
        let click = |app: &mut QCSimApp, label: &str| {
            let texts = render(app, vec![]);
            let pos = texts
                .iter()
                .find(|(t, _)| t == label)
                .unwrap_or_else(|| panic!("Missing control {label}"))
                .1;
            for pressed in [true, false] {
                render(
                    app,
                    vec![
                        Event::PointerMoved(pos),
                        Event::PointerButton {
                            pos,
                            button: PointerButton::Primary,
                            pressed,
                            modifiers: Default::default(),
                        },
                    ],
                );
            }
        };
        app.state.ui_state.active_central_tab = CentralPanelTab::Molecule;
        click(&mut app, "Generate Hamiltonian");
        click(&mut app, "Qubit");
        assert!(render(&mut app, vec![])
            .iter()
            .any(|(text, _)| text == "XX"));
        click(&mut app, "Edit in Circuit tab");
        click(&mut app, "Cancel");
        assert_eq!(
            app.state.ui_state.active_central_tab,
            CentralPanelTab::Molecule
        );
        click(&mut app, "Edit in Circuit tab");
        click(&mut app, "Replace circuit");
        assert_eq!(
            app.state.ui_state.active_central_tab,
            CentralPanelTab::Circuit
        );
        assert_eq!(app.state.ui_state.layout_view, LayoutView::Orbitals);
        assert_eq!(app.state.ui_state.current_timestep, 0);
        let circuit = &app.state.circuit_state.circuit;
        assert_eq!(circuit.steps.len(), 5);
        assert!(circuit.steps.iter().flatten().all(|op| op.name.is_some()));
        let energy = |app: &QCSimApp| {
            app.state
                .ui_state
                .experiment
                .as_ref()
                .and_then(|e| e.molecule())
                .unwrap()
                .expectation(app.state.simulation_state.quantum_state.as_ref().unwrap())
                .unwrap()
        };
        // PySCF/STO-3G H2 at 0.740 Å, including nuclear repulsion.
        assert!((energy(&app) - -1.1167593074).abs() < 1e-7);
        for step in 1..=5 {
            app.handle_message(Message::SelectTimestep(step));
            assert!(energy(&app).is_finite());
        }
        assert!((energy(&app) - -1.1372838345).abs() < 1e-7);
        click(&mut app, "Clear");
        assert!(app.state.ui_state.molecule.preparation().is_none());
        let empty = render(&mut app, vec![]);
        assert!(empty
            .iter()
            .any(|(text, _)| text.contains("Place at least two atoms")));
        assert!(!empty.iter().any(|(text, _)| text == "Generate Hamiltonian"));
        // The editor keeps the geometry used to calculate its Hamiltonian.
        let exported = app
            .state
            .ui_state
            .experiment
            .as_ref()
            .and_then(|e| e.molecule())
            .unwrap();
        assert_eq!(exported.operator.atoms().len(), 2);
        assert!((energy(&app) - -1.1372838345).abs() < 1e-7);
        app.handle_message(Message::ChangeQubits(3));
        assert!(app.state.ui_state.experiment.is_none());
        assert_eq!(app.state.ui_state.layout_view, LayoutView::Plane);
    }
}
