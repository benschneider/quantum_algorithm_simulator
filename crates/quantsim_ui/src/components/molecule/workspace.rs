//! The guided scan and free placement both export through the circuit editor.
use super::{
    builder::Builder, model, open_in_editor, primary, show_hamiltonian, MoleculeEnergy, WaterLesson,
};
use egui::Ui;
use quantsim_core::circuit::Circuit;

#[derive(Debug, Default, Clone, Copy, PartialEq)]
enum Mode {
    #[default]
    Builder,
    Water,
}

#[derive(Debug)]
struct Generated {
    model: model::Model,
    circuit: Circuit,
    energy: f64,
}

#[derive(Debug, Default)]
pub(crate) struct Lesson {
    mode: Mode,
    pub(super) water: WaterLesson,
    builder: Builder,
    generated: Option<Generated>,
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
            ui.weak("Under construction");
            if self.mode != previous {
                self.confirm = false;
                self.water.confirm = false;
            }
        });
        if self.mode == Mode::Water {
            return self.water.show(ui);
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
        match model::generate_geometry(&self.builder.atoms, self.builder.charge) {
            Ok(model) => {
                let (circuit, energy) = model::preparation(&model);
                self.generated = Some(Generated {
                    model,
                    circuit,
                    energy,
                });
                self.error = None;
            }
            Err(error) => {
                self.generated = None;
                self.error = Some(error);
            }
        }
    }

    fn inspector(&mut self, ui: &mut Ui) -> bool {
        ui.group(|ui| {
            ui.set_min_width(ui.available_width());
            ui.heading(self.builder.title());
            ui.label("Model: STO-3G · closed-shell singlet · 2 active electrons");
            ui.label("The active orbitals are the highest occupied and lowest empty Hartree–Fock orbitals. Lower orbitals stay doubly occupied.");
            if self.generated.is_none() && primary(ui, "Generate Hamiltonian") {
                self.generate();
            }
            if let Some(message) = &self.error {
                ui.colored_label(ui.visuals().error_fg_color, message);
            }
            let Some(result) = &self.generated else { return false };
            ui.separator();
            show_hamiltonian(ui, &result.model, &mut self.view, &mut self.term);
            ui.separator();
            ui.label(format!("Lowest active-space singlet energy   {:.6} Eh", result.energy));
            ui.label("Five gates prepare the calculated state. Open the circuit to step through them or edit a rotation and see how the energy changes.");
            open_in_editor(ui, &mut self.confirm)
        }).inner
    }

    pub(crate) fn water_preparation(&self) -> Option<(&Circuit, usize, MoleculeEnergy)> {
        self.water.preparation()
    }

    pub(crate) fn preparation(&self) -> Option<(&Circuit, usize, MoleculeEnergy)> {
        if self.mode == Mode::Water {
            return self.water.preparation();
        }
        let result = self.generated.as_ref()?;
        let atoms = &self.builder.atoms;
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
                electrons: electrons as usize,
                h: result.model.h,
                reference: result.energy,
            },
        ))
    }
}

#[cfg(test)]
mod tests {
    use crate::{messages::Message, state::ui_state::CentralPanelTab, QCSimApp};
    use egui::{Event, PointerButton, Pos2, Shape};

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
        assert_eq!(app.state.ui_state.current_timestep, 0);
        let circuit = &app.state.circuit_state.circuit;
        assert_eq!(circuit.steps.len(), 5);
        assert!(circuit.steps.iter().flatten().all(|op| op.name.is_some()));
        let energy = |app: &QCSimApp| {
            app.state
                .ui_state
                .molecule_energy
                .as_ref()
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
        click(&mut app, "Generate Hamiltonian");
        assert!(app.state.ui_state.molecule.error.is_some());
        // The current editor has its own copy of the exported Hamiltonian.
        assert!((energy(&app) - -1.1372838345).abs() < 1e-7);
    }
}
