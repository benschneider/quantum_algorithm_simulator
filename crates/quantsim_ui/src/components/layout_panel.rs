mod interaction_layout;
mod follow_wire;

use super::{
    qubit_layout::{arrangement_regions, draw_map, regions_at_step, site_name},
    site_readout::{self, SiteReadout},
    spacetime_stack::draw_stack,
};
use crate::{
    messages::Message,
    state::{
        ui_state::{CentralPanelTab, LayoutView, StackCamera},
        AppState, SimulationState,
    },
};
use quantsim_core::circuit::{Circuit, QubitLayout};

pub(crate) fn show(ui: &mut egui::Ui, state: &mut AppState, messages: &mut Vec<Message>) {
    let offset = state.circuit_state.display_column_offset();
    let circuit = &state.circuit_state.circuit;
    let view = &mut state.ui_state;
    let floating = view.inspector_floating;
    let full_layout = view.active_central_tab == CentralPanelTab::Layout;
    let step = view.current_timestep;
    let readout = SiteReadout::for_step(circuit, step, &state.simulation_state);

    ui.horizontal_wrapped(|ui| {
        let molecule = view.experiment.as_ref().and_then(|e| e.molecule()).is_some();
        if molecule {
            ui.selectable_value(
                &mut view.layout_view,
                LayoutView::Orbitals,
                "2D molecule",
            );
        }
        ui.selectable_value(
            &mut view.layout_view,
            LayoutView::Plane,
            if molecule { "2D wires" } else { "2D layout" },
        );
        ui.selectable_value(&mut view.layout_view, LayoutView::Stack, "3D stack");
        ui.selectable_value(&mut view.layout_view, LayoutView::Follow, "Follow wire")
            .on_hover_text("Follow one wire's gates through the current section.");
        if matches!(view.layout_view, LayoutView::Plane | LayoutView::Stack) {
            if ui.button("Arrange by interactions")
                .on_hover_text("Group wires by shared checks and gate interactions. Gates near the selected step have more weight. Step 0 weighs all steps equally.")
                .clicked()
            {
                let draft = view.layout_draft.get_or_insert_with(|| circuit.layout.clone().unwrap_or_default());
                let inferred = state.circuit_state.inferred_check_regions
                    .get_or_insert_with(|| circuit.infer_check_regions());
                draft.positions = interaction_layout::positions(
                    circuit,
                    step,
                    &arrangement_regions(draft, inferred),
                    &draft.links,
                );
            }
            if full_layout && view.layout_draft.is_none() && ui.button("Edit layout").clicked() {
                view.layout_draft = Some(
                    circuit.layout.clone().unwrap_or_else(|| QubitLayout::wire_order(circuit.num_qubits)),
                );
                view.selected_layout_wire.get_or_insert(0);
            }
        }
        if ui.small_button(if floating { "Dock Inspector" } else { "Float Inspector" })
            .on_hover_text(if floating { "Return the Inspector to the editor." } else { "Open a movable, resizable Inspector." })
            .clicked() {
            view.inspector_floating = !floating;
        }
        if !full_layout && ui.small_button("Open Layout").clicked() {
            view.inspector_floating = false;
            view.active_central_tab = CentralPanelTab::Layout;
        }
    });
    ui.horizontal_wrapped(|ui| {
        let global_step = step + offset;
        let caption = match (global_step, circuit.section_at(step)) {
            (0, _) => "Step 0 · Initial state".to_owned(),
            (_, Some(section)) => format!("Step {global_step} · {}", section.label),
            _ => format!("Step {global_step}"),
        };
        ui.label(caption);
        if floating {
            if ui.add_enabled(step > 0, egui::Button::new("Previous step")).clicked() {
                messages.push(Message::ReadInspectorStep(step - 1));
            }
            if ui.add_enabled(step < circuit.steps.len(), egui::Button::new("Next step")).clicked() {
                messages.push(Message::ReadInspectorStep(step + 1));
            }
        }
        if !circuit.sections.is_empty() {
            ui.menu_button("Read section", |ui| {
                egui::ScrollArea::vertical().max_height(240.0).show(ui, |ui| {
                    for section in &circuit.sections {
                        if ui.button(format!("{} · step {}", section.label, section.end)).clicked() {
                            messages.push(Message::ReadInspectorStep(section.end));
                            ui.close();
                        }
                    }
                });
            });
        }
        if view.layout_view == LayoutView::Orbitals {
            if state.simulation_state.quantum_state.is_none()
                && ui.small_button("Read this step").clicked()
            {
                messages.push(Message::SelectTimestep(step));
            }
        } else {
            ui.separator();
            if matches!(readout, SiteReadout::Unavailable) {
                if ui.small_button("Read this step for P(1)").clicked() {
                    messages.push(Message::SelectTimestep(step));
                }
            } else {
                site_readout::legend(ui);
            }
        }
    });
    if view.layout_view != LayoutView::Orbitals {
        if let Some(section) = circuit.section_at(step).filter(|s| !s.description.is_empty()) {
            ui.add(egui::Label::new(&section.description).wrap());
        }
        if let Some(walk) = state.simulation_state.walkthrough.as_ref()
            .filter(|walk| walk.wire_one.iter().any(Option::is_none))
        {
            let estimate = walk.required_bytes
                .map(super::circuit_controls::workspace_size)
                .unwrap_or_else(|| "unavailable".into());
            let skipped = walk.first_skipped_step
                .map(|step| format!(" · first skipped step {step}"))
                .unwrap_or_default();
            let marker = if walk.wire_one.iter().all(Option::is_none) { "?" } else { "*" };
            ui.small(format!("{marker} · Fallback workspace estimate {estimate}{skipped}"))
                .on_hover_text("Estimated workspace for the selected fallback calculation. Each group reuses the same workspace.");
        }
        site_readout::show_ancillas(ui, circuit, readout);
    }
    ui.separator();
    let stack = match view.layout_view {
        LayoutView::Follow => {
            follow_wire::show(ui, circuit, step, &mut view.selected_layout_wire, readout, messages);
            return;
        }
        LayoutView::Orbitals => {
            if let Some(super::molecule::EditorExperiment::Molecule(molecule)) = &mut view.experiment {
                molecule.show_orbitals(ui, step, state.simulation_state.quantum_state.as_ref());
            }
            return;
        }
        LayoutView::Plane => false,
        LayoutView::Stack => true,
    };
    let fallback;
    let saved = if let Some(layout) = &circuit.layout {
        layout
    } else {
        fallback = QubitLayout::wire_order(circuit.num_qubits);
        &fallback
    };
    // A wire can temporarily share a site while its coordinates are being edited.
    // Draw the saved arrangement until every site in the preview is distinct.
    let validation = view
        .layout_draft
        .as_ref()
        .and_then(|draft| draft.validate(circuit.num_qubits).err());
    let visible = view
        .layout_draft
        .as_ref()
        .filter(|_| validation.is_none())
        .unwrap_or(saved);
    let inferred = state.circuit_state.inferred_check_regions
        .get_or_insert_with(|| circuit.infer_check_regions());
    let regions = regions_at_step(visible, inferred, step);
    if stack {
        if let Some((wire, step)) = draw_stack(
            ui,
            circuit,
            (visible, regions),
            (step, view.selected_layout_wire),
            &mut view.stack_camera,
            full_layout || floating,
            readout,
        ) {
            messages.push(Message::InspectLayoutSite { wire, step });
        }
        stack_inspector(
            ui,
            circuit,
            step,
            view.selected_layout_wire,
            &state.simulation_state,
            messages,
        );
        if full_layout {
            egui::CollapsingHeader::new("Camera")
                .show(ui, |ui| camera_controls(ui, &mut view.stack_camera));
        }
    } else {
        draw_map(ui, circuit, (visible, regions), step, &mut view.selected_layout_wire, readout);
    }
    if let Some(draft) = view.layout_draft.as_mut() {
        ui.separator();
        if full_layout {
            let wire = view.selected_layout_wire.get_or_insert(0);
            edit_layout(ui, draft, wire);
        }
        // Revalidate after this frame's edits so Save responds to the current inputs.
        let error = draft.validate(circuit.num_qubits).err();
        if let Some(reason) = &error {
            ui.colored_label(ui.visuals().error_fg_color, reason);
        }
        let mut cancel = false;
        ui.horizontal(|ui| {
            if ui
                .add_enabled(error.is_none(), egui::Button::new("Save layout"))
                .clicked()
            {
                messages.push(Message::SaveLayout);
            }
            cancel = ui.button("Cancel").clicked();
        });
        if cancel {
            view.layout_draft = None;
        }
    } else {
        if full_layout && circuit.layout.is_none() {
            ui.weak("Shown in wire order. Edit layout to assign positions and links.");
        }
        if let Some(section) = circuit.sections.iter().find(|section| section.end > step) {
            let caption = format!("Read after {} (step {})", section.label, section.end);
            if ui.small_button(caption).clicked() {
                messages.push(Message::ReadInspectorStep(section.end));
            }
        }
    }
}

fn stack_inspector(
    ui: &mut egui::Ui,
    circuit: &Circuit,
    step: usize,
    selected: Option<usize>,
    simulation: &SimulationState,
    messages: &mut Vec<Message>,
) {
    ui.horizontal_wrapped(|ui| {
        ui.label("Inspect");
        let label = |wire| {
            let name = site_name(circuit, wire);
            if circuit.qubit_roles[wire] == Some(quantsim_core::circuit::QubitRole::Ancilla) {
                format!("{name} (q{wire})")
            } else {
                name
            }
        };
        egui::ComboBox::from_id_salt("stack_site")
            .selected_text(selected.map_or_else(|| "Select wire".into(), label))
            .show_ui(ui, |ui| {
                for wire in 0..circuit.num_qubits {
                    if ui
                        .selectable_label(selected == Some(wire), label(wire))
                        .clicked()
                    {
                        messages.push(Message::InspectLayoutSite { wire, step });
                    }
                }
            });
        if let Some(wire) = selected {
            let operation = step
                .checked_sub(1)
                .and_then(|i| circuit.steps.get(i))
                .and_then(|ops| ops.iter().find(|op| op.qubits.contains(&(wire as u32))));
            if let Some(op) = operation {
                let wires = op
                    .qubits
                    .iter()
                    .map(|q| format!("q{q}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                let caption = format!("{} ({wires})", op.id);
                ui.label(match &op.name {
                    Some(name) => format!("{caption} · {name}"),
                    None => caption,
                });
            } else if step == 0 {
                ui.label("Initial state");
            } else {
                ui.label("Idle at this step");
            }
            if let Some(group) = simulation.group_wires(wire) {
                if group.len() == 1 {
                    ui.label("Independent");
                } else {
                    ui.label(format!("{}-qubit group", group.len()))
                        .on_hover_ui(|ui| {
                            let mut wires = group.to_vec();
                            wires.sort_unstable();
                            ui.label(
                                wires
                                    .iter()
                                    .map(|q| format!("q{q}"))
                                    .collect::<Vec<_>>()
                                    .join(", "),
                            );
                        });
                }
            }
        }
    });
}

fn camera_controls(ui: &mut egui::Ui, camera: &mut StackCamera) {
    ui.horizontal_wrapped(|ui| {
        ui.add(
            egui::Slider::new(&mut camera.yaw, -180.0..=180.0)
                .text("Orbit")
                .suffix("°")
                .step_by(1.0),
        );
        ui.add(
            egui::Slider::new(&mut camera.pitch, 0.0..=75.0)
                .text("Tilt")
                .suffix("°")
                .step_by(1.0),
        );
        if ui.small_button("Reset angles").clicked() {
            *camera = StackCamera::default();
        }
    });
}

fn edit_layout(ui: &mut egui::Ui, draft: &mut QubitLayout, wire: &mut usize) {
    let count = draft.positions.len();
    ui.horizontal_wrapped(|ui| {
        ui.label("Arrange as");
        let presets = [
            ("Line", QubitLayout::line as fn(usize) -> QubitLayout),
            ("Grid", QubitLayout::grid),
            ("Ring", QubitLayout::ring),
        ];
        for (name, preset) in presets {
            if ui.button(name).clicked() {
                let mut layout = preset(count);
                layout.check_regions = std::mem::take(&mut draft.check_regions);
                *draft = layout;
            }
        }
    });
    ui.horizontal_wrapped(|ui| {
        ui.label("Site");
        egui::ComboBox::from_id_salt("layout_wire")
            .width(60.0)
            .selected_text(format!("q{wire}"))
            .show_ui(ui, |ui| {
                for index in 0..count {
                    ui.selectable_value(wire, index, format!("q{index}"));
                }
            });
        if let Some([x, y]) = draft.positions.get_mut(*wire) {
            ui.label("X");
            ui.add(egui::DragValue::new(x));
            ui.label("Y");
            ui.add(egui::DragValue::new(y));
        }
    });
    if count > 1 {
        ui.collapsing(format!("Links from q{wire}"), |ui| ui.horizontal_wrapped(|ui| {
            for other in (0..count).filter(|other| other != wire) {
                let existing = draft
                    .links
                    .iter()
                    .position(|edge| *edge == [*wire, other] || *edge == [other, *wire]);
                let mut linked = existing.is_some();
                if ui.checkbox(&mut linked, format!("q{other}")).changed() {
                    if let Some(index) = existing {
                        draft.links.remove(index);
                    } else {
                        draft.links.push([*wire, other]);
                    }
                }
            }
        }));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::QCSimApp;

    #[test]
    fn arranging_from_either_view_previews_shared_checks_and_preserves_the_layout_metadata() {
        use egui::{Event, Modifiers, PointerButton, Pos2, Rect, Shape};
        for (example, step, view) in [
            ("error_correction_steane.json", 12, LayoutView::Plane),
            (
                "error_correction_lattice_surgery.json",
                11,
                LayoutView::Stack,
            ),
        ] {
            let mut app = QCSimApp::default();
            app.handle_message(Message::LoadTemplate(example.into()));
            app.handle_message(Message::ReadInspectorStep(step));
            app.state.ui_state.layout_view = view;
            let saved = app.state.circuit_state.circuit.layout.clone().unwrap();
            let ctx = egui::Context::default();
            let mut render = |events| {
                ctx.run(
                    egui::RawInput {
                        screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(1100., 800.))),
                        events,
                        ..Default::default()
                    },
                    |ctx| {
                        egui::CentralPanel::default()
                            .show(ctx, |ui| show(ui, &mut app.state, &mut vec![]));
                    },
                )
            };
            let pos = render(vec![])
                .shapes
                .into_iter()
                .find_map(|s| match s.shape {
                    Shape::Text(t) if t.galley.text() == "Arrange by interactions" => {
                        Some(t.pos + t.galley.size() * 0.5)
                    }
                    _ => None,
                })
                .unwrap();
            for pressed in [true, false] {
                render(vec![
                    Event::PointerMoved(pos),
                    Event::PointerButton {
                        pos,
                        button: PointerButton::Primary,
                        pressed,
                        modifiers: Modifiers::NONE,
                    },
                ]);
            }
            let circuit = &app.state.circuit_state.circuit;
            let draft = app.state.ui_state.layout_draft.as_ref().expect(example);
            assert_eq!(circuit.layout.as_ref(), Some(&saved));
            assert_eq!(draft.links, saved.links);
            assert_eq!(draft.check_regions, saved.check_regions);
            draft
                .validate_for_circuit(circuit.num_qubits, circuit.steps.len())
                .unwrap();
            assert_ne!(
                draft.positions,
                interaction_layout::positions(circuit, step, &[], &draft.links)
            );
            assert_eq!(app.state.ui_state.current_timestep, step);
        }
    }

    #[test]
    fn parity_regions_follow_edits_across_layout_views() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("plaquette_z_check.json".into()));
        app.handle_message(Message::ReadInspectorStep(5));
        let ctx = egui::Context::default();
        let draw = |app: &mut QCSimApp, view| {
            app.state.ui_state.layout_view = view;
            let _ = ctx.run(Default::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| show(ui, &mut app.state, &mut vec![]));
            });
        };
        draw(&mut app, LayoutView::Plane);
        let cached = app.state.circuit_state.inferred_check_regions.as_ref().unwrap();
        assert_eq!(cached.len(), 1);
        assert_eq!(cached[0].wires.len(), 4);
        let first = cached.as_ptr();
        app.handle_message(Message::ReadInspectorStep(4));
        draw(&mut app, LayoutView::Stack);
        assert_eq!(first, app.state.circuit_state.inferred_check_regions.as_ref().unwrap().as_ptr());
        app.handle_message(Message::SetQubitRole { row: 4, role: None });
        draw(&mut app, LayoutView::Stack);
        assert!(app.state.circuit_state.inferred_check_regions.as_ref().unwrap().is_empty());
    }

    #[test]
    fn steane_inspector_shows_the_evolving_ancilla_readout_in_place() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("error_correction_steane.json".into()));
        app.state.ui_state.show_results_window = false;
        let ctx = egui::Context::default();
        for (step, expected) in [
            (12, ["q12 0", "q11 0", "q10 0", "q9 1", "q8 0", "q7 1"]),
            (13, ["q12 50.00%", "q11 50.00%", "q10 50.00%", "q9 1", "q8 0", "q7 1"]),
            (18, ["q12 1", "q11 0", "q10 1", "q9 1", "q8 0", "q7 1"]),
        ] {
            app.handle_message(Message::ReadInspectorStep(step));
            assert_eq!(app.state.ui_state.active_central_tab, CentralPanelTab::Circuit);
            assert!(!app.state.ui_state.show_results_window);
            let frame = ctx.run(Default::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| show(ui, &mut app.state, &mut vec![]));
            });
            for label in expected {
                assert!(frame.shapes.iter().any(|s| {
                    matches!(&s.shape, egui::Shape::Text(t) if t.galley.text() == label)
                }), "step {step} missing {label}");
            }
        }
    }
}
