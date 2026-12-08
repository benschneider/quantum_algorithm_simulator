use crate::messages::Message;
use crate::state::simulation_state::StepAvailability;
use crate::state::ui_state::{DraggedItem, PlacementMode};
use crate::state::AppState;
use crate::ui::circuit_grid::{self, GridCell};
use egui::{Color32, RichText};
use quantsim_core::circuit::QubitRole;

// Match egui's disclosure icon even when the active font has no triangle glyph.
fn paint_disclosure(ui: &mut egui::Ui, response: &egui::Response, center: egui::Pos2, open: bool) {
    let mut icon = response.clone();
    icon.rect = egui::Rect::from_center_size(center, egui::vec2(12., 12.));
    egui::collapsing_header::paint_default_icon(ui, if open { 1. } else { 0. }, &icon);
}

fn role_name(role: Option<QubitRole>) -> &'static str {
    match role {
        Some(QubitRole::Data) => "Data",
        Some(QubitRole::Ancilla) => "Ancilla",
        None => "Unlabeled",
    }
}

/// Keep the selection fill for the current step. The border and label encode
/// budget availability independently, including on a selected header.
fn budget_header<'a>(
    ui: &egui::Ui,
    label: &str,
    active: bool,
    availability: Option<StepAvailability>,
) -> egui::Button<'a> {
    let (suffix, color) = match availability {
        Some(StepAvailability::Unavailable) => ("?", ui.visuals().error_fg_color),
        Some(StepAvailability::Partial) => ("*", ui.visuals().warn_fg_color),
        None => return egui::Button::selectable(active, label.to_owned()),
    };
    egui::Button::selectable(active, format!("{label} {suffix}"))
        .frame_when_inactive(true)
        .stroke(egui::Stroke::new(2.0_f32, color))
}

fn budget_hint(mut hint: String, availability: Option<StepAvailability>, fold: bool) -> String {
    let detail = match (availability, fold) {
        (Some(StepAvailability::Unavailable), _) => "All wire readouts exceed the walkthrough budget.",
        (Some(StepAvailability::Partial), false) => "Some wire readouts exceed the walkthrough budget.",
        (Some(StepAvailability::Partial), true) => "This group contains steps with unavailable wire readouts.",
        (None, _) => return hint,
    };
    hint.push('\n');
    hint.push_str(detail);
    hint
}

fn placement_preview_colors(ui: &egui::Ui) -> (Color32, Color32) {
    if ui.visuals().dark_mode {
        (
            Color32::from_rgba_unmultiplied(92, 98, 112, 180),
            Color32::from_rgb(245, 247, 250),
        )
    } else {
        (
            Color32::from_rgba_unmultiplied(240, 245, 250, 225),
            Color32::from_rgb(20, 24, 30),
        )
    }
}

/// The `circuit_grid` module is responsible for rendering the quantum circuit
/// grid. It takes the circuit state and renders it as a grid of qubits and
/// timesteps.
///
/// This module also handles user interactions with the circuit grid, such as
/// placing, moving, and deleting gates. These interactions are translated
/// into messages that are dispatched to the message handlers.
pub fn circuit_grid(
    state: &mut AppState,
    ui: &mut egui::Ui,
    messages: &mut Vec<Message>,
    current_timestep: usize,
) {
    let circuit = &state.circuit_state.circuit;
    let folds = state.circuit_state.visible_folds();
    let grid = circuit_grid::calculate_grid_layout_with_folds(
        circuit,
        ui,
        state.circuit_state.num_timesteps,
        current_timestep,
        ui.clip_rect(),
        &folds,
    );

    let response = ui.interact(grid.rect, ui.id(), egui::Sense::click());
    if response.clicked() {
        state.ui_state.placement_mode = PlacementMode::Idle;
        state.ui_state.selected_gate = None;
    }

    let viewport = ui.clip_rect();
    let corner = grid.header_corner;
    let step_header_top = corner.top() + grid.grid_rect.top() - grid.rect.top();
    if !circuit.sections.is_empty() {
        ui.painter().text(
            egui::pos2(
                corner.left() + 4.0,
                (corner.top() + step_header_top) / 2.0,
            ),
            egui::Align2::LEFT_CENTER,
            "Section",
            egui::TextStyle::Small.resolve(ui.style()),
            ui.visuals().weak_text_color(),
        );
    }
    ui.painter().text(
        egui::pos2(corner.left() + 4.0, (step_header_top + corner.bottom()) / 2.0),
        egui::Align2::LEFT_CENTER,
        "Wire role",
        egui::TextStyle::Small.resolve(ui.style()),
        ui.visuals().weak_text_color(),
    );

    let columns = viewport.with_min_x(corner.right());
    let rows = viewport.with_min_y(corner.bottom());
    let body = columns.intersect(rows);
    let mut next_widget = 0;
    for cell in &grid.cells {
        // Preserve focus and pointer identity as cells enter and leave the viewport.
        let index = cell.widget_index(circuit.sections.len(), grid.num_qubits, grid.num_steps);
        // egui's ID counter is u64, but its skip API takes a platform-sized count.
        let mut skipped = index - next_widget;
        while skipped > usize::MAX as u64 {
            ui.skip_ahead_auto_ids(usize::MAX);
            skipped -= usize::MAX as u64;
        }
        ui.skip_ahead_auto_ids(skipped as usize);
        next_widget = index + 1;
        // Clip both painting and hit testing where a partial cell meets a pinned header.
        ui.set_clip_rect(match cell {
            GridCell::Section { .. } | GridCell::Timestep { .. } | GridCell::Folded { .. } => columns.with_max_y(corner.bottom()),
            GridCell::QubitLabel { .. } => rows.with_max_x(corner.right()),
            _ => body,
        });
        match cell {
            GridCell::QubitLabel { rect, row } => {
                let current = circuit.qubit_roles[*row];
                let label = match current {
                    Some(_) => format!("q{row}  {}", role_name(current)),
                    None => format!("q{row}"),
                };
                ui.place(*rect, |ui: &mut egui::Ui| {
                    egui::ComboBox::from_id_salt(("wire_role", row))
                        .width(rect.width())
                        .selected_text(label)
                        .show_ui(ui, |ui| {
                            for role in [None, Some(QubitRole::Data), Some(QubitRole::Ancilla)] {
                                if ui
                                    .selectable_label(role == current, role_name(role))
                                    .clicked()
                                {
                                    messages.push(Message::SetQubitRole { row: *row, role });
                                    ui.close();
                                }
                            }
                        })
                        .response
                })
                .on_hover_text("Choose the role of this wire");
            }
            GridCell::Section { rect, index } => {
                let section = &circuit.sections[*index];
                let active = (section.start..=section.end).contains(&current_timestep);
                // Keep the whole section in one parent ID slot as its controls change.
                ui.place(*rect, |ui: &mut egui::Ui| {
                    let mut title_rect = *rect;
                    if section.end > section.start && rect.width() >= 36. {
                        let folded = state.circuit_state.is_folded(section.start, section.end);
                        let action = if folded { "Expand" } else { "Collapse" };
                        let hint = format!("{action} {} (steps {}–{})", section.label, section.start, section.end);
                        let toggle_rect = rect.with_max_x(rect.left() + 19.);
                        let response = ui.place(toggle_rect, egui::Button::new("").frame(false))
                            .on_hover_text(&hint);
                        paint_disclosure(ui, &response, toggle_rect.center(), !folded);
                        ui.ctx().accesskit_node_builder(response.id, |node| node.set_label(hint));
                        if response.clicked() {
                            messages.push(Message::ToggleCircuitFold { start: section.start, end: section.end });
                        }
                        title_rect.min.x = toggle_rect.right();
                    }
                    let response = ui.place(title_rect, egui::Button::new(&section.label).selected(active).truncate())
                        .on_hover_ui(|ui| {
                            ui.label(format!("{} · steps {}–{}", section.label, section.start, section.end));
                            if !section.description.is_empty() { ui.label(&section.description); }
                            ui.label(format!("Inspect all wires after step {}", section.end));
                        });
                    if response.clicked() {
                        messages.push(Message::SelectTimestep(section.end));
                    }
                    response
                });
            }
            GridCell::Folded { rect, start, end } => {
                let active = (*start..=*end).contains(&current_timestep);
                let name = state.circuit_state.fold_label(*start, *end);
                let range = format!("{start}–{end}");
                let hint = match name {
                    Some(name) => format!("Expand {name} · steps {range}"),
                    None => format!("Expand steps {range}"),
                };
                let label = name.filter(|name| name.starts_with('×')).unwrap_or(&range);
                let mut flagged = state.circuit_state.walkthrough_steps.range(*start..=*end).peekable();
                let availability = flagged.peek().is_some().then(|| {
                    if flagged.filter(|(_, status)| **status == StepAvailability::Unavailable).count()
                        == end - start + 1
                    {
                        StepAvailability::Unavailable
                    } else {
                        StepAvailability::Partial
                    }
                });
                let hint = budget_hint(hint, availability, true);
                let button = budget_header(ui, label, active, availability).frame_when_inactive(true).truncate();
                let response = ui.place(*rect, button).on_hover_text(&hint);
                if label.chars().count() <= 4 && rect.width() >= 45. {
                    paint_disclosure(ui, &response, egui::pos2(rect.left() + 7., rect.center().y), false);
                }
                ui.ctx().accesskit_node_builder(response.id, |node| node.set_label(hint));
                if response.clicked() {
                    messages.push(Message::ToggleCircuitFold { start: *start, end: *end });
                }
            }
            GridCell::Timestep { rect, step } => {
                let availability = state.circuit_state.walkthrough_steps.get(step).copied();
                let button = budget_header(ui, &step.to_string(), *step == current_timestep, availability);
                let hint = budget_hint(format!("Inspect all wires after step {step}"), availability, false);
                let response = ui.place(*rect, button).on_hover_text(&hint);
                ui.ctx().accesskit_node_builder(response.id, |node| node.set_label(hint));
                if response.clicked() {
                    messages.push(Message::SelectTimestep(*step));
                }
            }
            GridCell::Gate(gate) => {
                let mut button =
                    egui::Button::new(RichText::new(&gate.label).color(gate.text_color))
                        .fill(gate.color);
                let mut tooltip = format!(
                    "{}\n{}\nQubits: {:?}\nParams: {:?}",
                    gate.full_name, gate.description, gate.qubits, gate.params
                );
                if state.cut_crosses_gate(gate.col + 1, gate.operation_index) {
                    button =
                        button.stroke(egui::Stroke::new(2.5_f32, ui.visuals().hyperlink_color));
                    tooltip.push_str("\nCrosses the selected cut");
                }
                let response = ui.place(gate.rect, button).on_hover_text(tooltip);
                ui.ctx().accesskit_node_builder(response.id, |node| {
                    node.set_label(format!(
                        "{} on wire {}, step {}",
                        gate.full_name, gate.row, gate.col + 1
                    ));
                });

                if response.drag_started() {
                    let payload = DraggedItem::GridGate(gate.row, gate.col);
                    egui::DragAndDrop::set_payload(ui.ctx(), payload);
                }

                if response.clicked() {
                    state.ui_state.placement_mode = PlacementMode::Idle;
                    messages.push(Message::SelectGateForEditing(gate.qubits[0], gate.col));
                }

                if response.secondary_clicked() {
                    messages.push(Message::DeleteGate(gate.row, gate.col));
                }
            }
            GridCell::Empty { rect, row, col } => {
                let is_placing = matches!(state.ui_state.placement_mode, PlacementMode::Placing);
                let response = ui.place(*rect, egui::Button::new("").sense(egui::Sense::click()));
                ui.ctx().accesskit_node_builder(response.id, |node| {
                    node.set_label(format!("Empty cell, wire {row}, step {}", col + 1));
                });

                if is_placing && response.hovered() {
                    ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
                    ui.painter().rect_stroke(
                        *rect,
                        0.0,
                        egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(255, 255, 0)),
                        egui::StrokeKind::Middle,
                    );
                }

                if response.clicked() {
                    if let Some(gate) = state.ui_state.selected_gate.clone() {
                        let arity = state
                            .circuit_state
                            .circuit
                            .registry
                            .get_meta(&gate)
                            .map(|m| m.arity.as_usize())
                            .unwrap_or(1);

                        let mut new_placement_mode = None;

                        if let PlacementMode::PendingPlacement { qubits, col } =
                            &mut state.ui_state.placement_mode
                        {
                            if !qubits.contains(row) {
                                qubits.push(*row);
                            }

                            if qubits.len() == arity {
                                messages.push(Message::PlaceMultiQubitGate(
                                    gate,
                                    qubits.clone(),
                                    *col,
                                ));
                                new_placement_mode = Some(PlacementMode::Placing);
                            }
                        } else if matches!(&state.ui_state.placement_mode, PlacementMode::Placing) {
                            if arity == 1 {
                                messages.push(Message::PlaceGate(gate, *row, *col));
                                new_placement_mode = Some(PlacementMode::Placing);
                            } else {
                                new_placement_mode = Some(PlacementMode::PendingPlacement {
                                    qubits: vec![*row],
                                    col: *col,
                                });
                            }
                        }

                        if let Some(mode) = new_placement_mode {
                            state.ui_state.placement_mode = mode;
                        }
                    }
                }

                if let Some(payload) = egui::DragAndDrop::payload::<DraggedItem>(ui.ctx()) {
                    if response.hovered() {
                        match payload.as_ref() {
                            DraggedItem::Gate(gate_id) => {
                                messages.push(Message::PlaceGate(gate_id.clone(), *row, *col));
                                egui::DragAndDrop::clear_payload(ui.ctx());
                            }
                            DraggedItem::GridGate(from_row, from_col) => {
                                messages.push(Message::MoveGate(*from_row, *from_col, *row, *col));
                                egui::DragAndDrop::clear_payload(ui.ctx());
                            }
                        }
                    }
                }
            }
        }
    }

    ui.set_clip_rect(body);
    if ui.input(|i| i.key_pressed(egui::Key::Escape)) || ui.input(|i| i.pointer.secondary_clicked())
    {
        if let PlacementMode::PendingPlacement { .. } = state.ui_state.placement_mode {
            state.ui_state.placement_mode = PlacementMode::Idle;
            state.ui_state.selected_gate = None;
        }
    }

    if ui.input(|i| i.pointer.any_released()) {
        if let Some(payload) = egui::DragAndDrop::payload::<DraggedItem>(ui.ctx()) {
            if let DraggedItem::GridGate(row, col) = payload.as_ref() {
                let pos = ui.input(|i| i.pointer.hover_pos().unwrap_or_default());
                let on_fold = grid.cells.iter().any(|cell| matches!(cell, GridCell::Folded { rect, .. } if rect.contains(pos)));
                if !on_fold && !grid.grid_rect.intersect(body).contains(pos) {
                    messages.push(Message::DeleteGate(*row, *col));
                }
            }
            egui::DragAndDrop::clear_payload(ui.ctx());
        }
    }

    if let PlacementMode::PendingPlacement { qubits, col } = &state.ui_state.placement_mode {
        ui.ctx().set_cursor_icon(egui::CursorIcon::Crosshair);

        if let Some(hover_pos) = ui.input(|i| i.pointer.hover_pos()) {
            let (gate_color, text_color) = placement_preview_colors(ui);
            let font_id = egui::FontId::proportional(14.0);

            // Keep a pending connection anchored on its first wire even if the
            // user scrolls that wire out of view before choosing its target.
            let placed_qubit_rects: Vec<_> = qubits
                .iter()
                .filter_map(|&row| grid.qubit_cell_rect(row, *col))
                .collect();

            // Draw ghost gates for already placed qubits
            for (i, rect) in placed_qubit_rects.iter().enumerate() {
                ui.painter().rect_filled(*rect, 5.0, gate_color);
                if let Some(gate_id) = &state.ui_state.selected_gate {
                    let text = format!("{}_{}", gate_id, i + 1);
                    ui.painter().text(
                        rect.center(),
                        egui::Align2::CENTER_CENTER,
                        text,
                        font_id.clone(),
                        text_color,
                    );
                }
            }

            // Draw connecting lines and ghost gate for the hover position
            if let Some(last_rect) = placed_qubit_rects.last() {
                let start_pos = last_rect.center();
                ui.painter().line_segment(
                    [start_pos, hover_pos],
                    egui::Stroke::new(2.0_f32, egui::Color32::YELLOW),
                );
            }

            let hover_cell = grid.cells.iter().find(|c| match c {
                GridCell::Empty { rect, .. } => rect.contains(hover_pos),
                _ => false,
            });

            if let Some(GridCell::Empty { rect, row, .. }) = hover_cell {
                if !qubits.contains(row) {
                    ui.painter().rect_filled(*rect, 5.0, gate_color);
                    if let Some(gate_id) = &state.ui_state.selected_gate {
                        let text = format!("{}_{}", gate_id, qubits.len() + 1);
                        ui.painter().text(
                            rect.center(),
                            egui::Align2::CENTER_CENTER,
                            text,
                            font_id,
                            text_color,
                        );
                    }
                }
            }
        }
    }
    ui.set_clip_rect(viewport);
}

#[cfg(test)]
mod budget_tests {
    use super::*;

    fn header_labels(ctx: &egui::Context, state: &mut AppState) -> Vec<String> {
        let frame = ctx.run(Default::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                circuit_grid(state, ui, &mut Vec::new(), 2);
            });
        });
        frame.shapes.into_iter().filter_map(|s| match s.shape {
            egui::Shape::Text(t) => Some(t.galley.text().to_owned()),
            _ => None,
        }).collect()
    }

    #[test]
    fn column_labels_show_unknown_partial_and_unmarked_steps_including_folds() {
        let ctx = egui::Context::default();
        let mut state = AppState::default();
        let grid = &mut state.circuit_state;
        grid.walkthrough_steps.insert(2, StepAvailability::Unavailable);
        grid.walkthrough_steps.insert(3, StepAvailability::Partial);
        let labels = header_labels(&ctx, &mut state);
        for label in ["1", "2 ?", "3 *", "4"] {
            assert!(labels.iter().any(|s| s == label), "missing {label}: {labels:?}");
        }
        state.circuit_state.toggle_fold(2, 3);
        assert!(header_labels(&ctx, &mut state).iter().any(|s| s == "2–3 *"));
        state.circuit_state.walkthrough_steps.insert(3, StepAvailability::Unavailable);
        assert!(header_labels(&ctx, &mut state).iter().any(|s| s == "2–3 ?"));
        state.circuit_state.walkthrough_steps.clear();
        assert!(header_labels(&ctx, &mut state).iter().any(|s| s == "2–3"));
    }
}
