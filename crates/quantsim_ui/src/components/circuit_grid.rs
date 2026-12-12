use super::circuit_controls::workspace_size;
use crate::messages::Message;
use crate::state::circuit_state::StepMarker;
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

/// Explain blank headers when a low budget still suffices, or screening is deferred.
pub(crate) fn walkthrough_status(ui: &mut egui::Ui, state: &AppState) {
    if state.ui_state.active_walkthrough_budget_bytes().is_none() {
        return;
    }
    let editor = &state.circuit_state;
    #[cfg(not(target_arch = "wasm32"))]
    if let Some(step) = editor.inspected_molecular_step() {
        if let Some(values) = state.simulation_state.walkthrough_wire_probabilities() {
            ui.label(format!("Recorded column {step} · {}/{} wire probabilities available", values.iter().flatten().count(), values.len()));
        }
        return;
    }
    let total = editor.circuit.steps.len();
    if total == 0 {
        return;
    }
    let preview = &editor.walkthrough_preview;
    let marked = editor.walkthrough_steps.len()
        - usize::from(editor.walkthrough_steps.contains_key(&0));
    let text = if preview.complete && marked == 0 {
        format!(
            "All {total} steps fit for wire readout · estimated peak {} per group",
            workspace_size(preview.peak_bytes)
        )
    } else {
        let mut status = if marked == 0 {
            String::new()
        } else {
            format!("{marked} of {total} steps have unavailable wire readouts")
        };
        if !preview.complete {
            if !status.is_empty() {
                status.push_str(" · ");
            }
            if (1..total).contains(&preview.steps) {
                status.push_str(&format!("Preview through step {} · ", preview.steps));
            }
            status.push_str("Select a step to check unresolved readouts");
        }
        status
    };
    let caption = ui.small(text);
    if preview.complete && marked == 0 {
        caption.on_hover_text(format!("{} bytes of estimated solver workspace. Each connected group reuses the budget.", preview.peak_bytes));
    }
}

/// A collapsed column is entirely unavailable only if every constituent step is.
fn folded_marker(
    marks: &std::collections::BTreeMap<usize, StepMarker>,
    start: usize,
    end: usize,
) -> Option<StepMarker> {
    let mut marked = marks.range(start..=end).peekable();
    marked.peek()?;
    let mut unavailable = 0;
    let mut required_bytes = Some(0_u64);
    for (_, mark) in marked {
        unavailable += usize::from(mark.availability == StepAvailability::Unavailable);
        required_bytes = required_bytes.zip(mark.required_bytes).map(|(a, b)| a.max(b));
    }
    let availability = if unavailable == end - start + 1 {
        StepAvailability::Unavailable
    } else {
        StepAvailability::Partial
    };
    Some(StepMarker { availability, required_bytes })
}

/// Use two lines inside the existing column so a workspace estimate does not widen the grid.
fn step_header(
    ui: &mut egui::Ui,
    rect: egui::Rect,
    label: &str,
    active: bool,
    marker: Option<StepMarker>,
    folded: bool,
) -> egui::Response {
    let Some(marker) = marker else {
        return ui.place(rect, egui::Button::selectable(active, label).frame_when_inactive(active || folded).truncate());
    };
    let (suffix, color) = match marker.availability {
        StepAvailability::Unavailable => ("?", ui.visuals().error_fg_color),
        StepAvailability::Partial => ("*", ui.visuals().warn_fg_color),
    };
    let response = ui.place(rect, egui::Button::selectable(active, "")
        .frame_when_inactive(true).stroke(egui::Stroke::new(2_f32, color)));
    let text_color = ui.style().interact_selectable(&response, active).text_color();
    let painter = ui.painter().with_clip_rect(rect.intersect(ui.clip_rect()));
    let title = format!("{label} {suffix}");
    let center = rect.center();
    let arrow_space = if folded && label.chars().count() <= 4 && rect.width() >= 45. { 9. } else { 0. };
    let font = egui::FontId::proportional(11.);
    let title_width = rect.width() - arrow_space - 3.;
    let title_center = egui::pos2(center.x + arrow_space * 0.5, center.y - 5.);
    let galley = painter.layout_no_wrap(title, font.clone(), text_color);
    if galley.size().x <= title_width {
        painter.galley(title_center - galley.size() * 0.5, galley, text_color);
    } else {
        // Truncate the range before the status marker, keeping both endpoints in the tooltip.
        let suffix = painter.layout_no_wrap(suffix.into(), font.clone(), text_color);
        let mut job = egui::text::LayoutJob::simple_singleline(label.into(), font, text_color);
        job.wrap.max_width = title_width - suffix.size().x - 2.;
        job.wrap.max_rows = 1;
        let galley = painter.layout_job(job);
        let left = title_center.x - title_width * 0.5;
        painter.galley(egui::pos2(left, title_center.y - galley.size().y * 0.5), galley, text_color);
        painter.galley(egui::pos2(left + title_width - suffix.size().x, title_center.y - suffix.size().y * 0.5),
                       suffix, text_color);
    }
    let size = marker.required_bytes.map(workspace_size).unwrap_or_else(|| "size ?".into());
    painter.text(center + egui::vec2(0., 6.), egui::Align2::CENTER_CENTER, size,
                 egui::FontId::proportional(9.), text_color);
    response
}

fn budget_hint(mut hint: String, marker: Option<StepMarker>, budget_bytes: Option<u64>, fold: bool) -> String {
    let Some(marker) = marker else { return hint };
    let detail = match (marker.availability, fold) {
        (StepAvailability::Unavailable, _) => "The walkthrough could not resolve any wire readouts within this budget.",
        (StepAvailability::Partial, false) => "The walkthrough could resolve only some wires within this budget.",
        (StepAvailability::Partial, true) => "This group contains steps with unavailable wire readouts.",
    };
    let scope = if fold { "Largest fallback workspace estimate across marked steps" }
                else { "Fallback workspace estimate at this step" };
    let size = marker.required_bytes.map(workspace_size).unwrap_or_else(|| "unknown".into());
    hint.push_str(&format!("\n{detail}\n{scope}: {size}."));
    if let Some(bytes) = marker.required_bytes.filter(|&n| n >= 1024 && n % 1024 != 0) {
        hint.push_str(&format!(" Exact estimate: {bytes} B."));
    }
    if let Some(budget) = budget_bytes {
        hint.push_str(&format!(" Budget per connected group: {}.", super::circuit_controls::budget_size(budget)));
    }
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
    let budget_bytes = state.ui_state.active_walkthrough_budget_bytes();
    let offset = state.circuit_state.display_column_offset();
    let (folds, molecular_groups) = state.circuit_state.grid_folds();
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
                    if !state.circuit_state.recorded_page_visible() && section.end > section.start && rect.width() >= 36. {
                        let group = molecular_groups.binary_search(&(section.start, section.end)).is_ok();
                        let folded = group || state.circuit_state.is_folded(section.start, section.end);
                        let action = if folded { "Expand" } else { "Collapse" };
                        let hint = format!("{action} {} (steps {}–{})", section.label, offset + section.start, offset + section.end);
                        let toggle_rect = rect.with_max_x(rect.left() + 19.);
                        let response = ui.place(toggle_rect, egui::Button::new("").frame(false))
                            .on_hover_text(&hint);
                        paint_disclosure(ui, &response, toggle_rect.center(), !folded);
                        ui.ctx().accesskit_node_builder(response.id, |node| node.set_label(hint));
                        if response.clicked() {
                            messages.push(if group {
                                Message::ToggleMolecularGateGroup { first: offset + section.start, last: offset + section.end }
                            } else {
                                Message::ToggleCircuitFold { start: section.start, end: section.end }
                            });
                        }
                        title_rect.min.x = toggle_rect.right();
                    }
                    let response = ui.place(title_rect, egui::Button::new(&section.label).selected(active).truncate())
                        .on_hover_ui(|ui| {
                            ui.label(format!("{} · steps {}–{}", section.label, offset + section.start, offset + section.end));
                            if !section.description.is_empty() { ui.label(&section.description); }
                            ui.label(format!("Inspect all wires after step {}", offset + section.end));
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
                let range = format!("{}–{}", offset + start, offset + end);
                if molecular_groups.binary_search(&(*start, *end)).is_ok() {
                    let first = offset + start;
                    let last = offset + end;
                    let ops = circuit.steps[start - 1..*end].iter().flatten();
                    let mut types = Vec::new();
                    for op in ops {
                        if !types.contains(&op.id) { types.push(op.id.clone()); }
                    }
                    let kinds = types.iter().map(ToString::to_string).collect::<Vec<_>>().join(", ");
                    let count: usize = circuit.steps[start - 1..*end].iter().map(Vec::len).sum();
                    let hint = format!("Expand gate group · columns {range} · {count} gates ({kinds})");
                    let marker = (!state.circuit_state.recorded_page_visible())
                        .then(|| folded_marker(&state.circuit_state.walkthrough_steps, *start, *end)).flatten();
                    let hint = budget_hint(hint, marker, budget_bytes, true);
                    let header = step_header(ui, *rect, &range, active, marker, true).on_hover_text(&hint);
                    ui.ctx().accesskit_node_builder(header.id, |node| node.set_label(hint.as_str()));
                    ui.set_clip_rect(body);
                    let band = egui::Rect::from_min_max(
                        egui::pos2(rect.left(), body.top()), egui::pos2(rect.right(), body.bottom().min(grid.grid_rect.bottom()))
                    ).intersect(body);
                    let band_click = if band.is_positive() {
                        let button = ui.interact(band, header.id.with("gate group"), egui::Sense::click());
                        ui.painter().text(band.center_top() + egui::vec2(0., 8.), egui::Align2::CENTER_TOP,
                            format!("{count} gates"), egui::FontId::proportional(11.), ui.visuals().text_color());
                        let clicked = button.clicked();
                        button.on_hover_text(&hint).on_hover_cursor(egui::CursorIcon::PointingHand);
                        clicked
                    } else { false };
                    if header.clicked() || band_click {
                        messages.push(Message::ToggleMolecularGateGroup { first, last });
                    }
                    continue;
                }
                let hint = match name {
                    Some(name) => format!("Expand {name} · steps {range}"),
                    None => format!("Expand steps {range}"),
                };
                let label = match name {
                    Some(quantsim_core::circuits::reversible::BLOCK_NAME) => "f(x)",
                    Some(name) if name.starts_with('×') => name,
                    _ => &range,
                };
                let marker = folded_marker(&state.circuit_state.walkthrough_steps, *start, *end);
                let hint = budget_hint(hint, marker, budget_bytes, true);
                let response = step_header(ui, *rect, label, active, marker, true).on_hover_text(&hint);
                if label.chars().count() <= 4 && rect.width() >= 45. {
                    paint_disclosure(ui, &response, egui::pos2(rect.left() + 7., rect.center().y), false);
                }
                ui.ctx().accesskit_node_builder(response.id, |node| node.set_label(hint));
                if response.clicked() {
                    messages.push(Message::ToggleCircuitFold { start: *start, end: *end });
                }
            }
            GridCell::Timestep { rect, step } => {
                let marker = (!state.circuit_state.recorded_page_visible()).then(|| state.circuit_state.walkthrough_steps.get(step).copied()).flatten();
                let global_step = step + offset;
                let hint = budget_hint(format!("Inspect all wires after step {global_step}"), marker, budget_bytes, false);
                let response = step_header(ui, *rect, &global_step.to_string(), *step == current_timestep, marker, false)
                    .on_hover_text(&hint);
                ui.ctx().accesskit_node_builder(response.id, |node| node.set_label(hint));
                if response.clicked() {
                    messages.push(Message::SelectTimestep(*step));
                }
            }
            GridCell::Gate(gate) => {
                let mut button =
                    egui::Button::new(RichText::new(&gate.label).color(gate.text_color))
                        .fill(gate.color);
                let continuation = circuit.steps[gate.col][gate.operation_index].evolution.is_some();
                let mut tooltip = if continuation {
                    gate.description.clone()
                } else {
                    format!("{}\n{}\nQubits: {:?}\nParams: {:?}",
                        gate.full_name, gate.description, gate.qubits, gate.params)
                };
                if state.cut_crosses_gate(gate.col + 1, gate.operation_index) {
                    button =
                        button.stroke(egui::Stroke::new(2.5_f32, ui.visuals().hyperlink_color));
                    tooltip.push_str("\nCrosses the selected cut");
                }
                let response = ui.place(gate.rect, button).on_hover_text(tooltip);
                ui.ctx().accesskit_node_builder(response.id, |node| {
                    node.set_label(format!(
                        "{} on wire {}, step {}",
                        gate.full_name, gate.row, gate.col + offset + 1
                    ));
                });

                if !state.circuit_state.streamed_read_only() && response.drag_started() {
                    let payload = DraggedItem::GridGate(gate.row, gate.col);
                    egui::DragAndDrop::set_payload(ui.ctx(), payload);
                }

                if response.clicked() {
                    state.ui_state.placement_mode = PlacementMode::Idle;
                    messages.push(if continuation {
                        Message::ExpandMolecularEvolution { row: gate.row, column: gate.col }
                    } else {
                        Message::SelectGateForEditing(gate.qubits[0], gate.col)
                    });
                }

                if !state.circuit_state.streamed_read_only() && response.secondary_clicked() {
                    messages.push(Message::DeleteGate(gate.row, gate.col));
                }
            }
            GridCell::Empty { rect, row, col } => {
                if state.circuit_state.streamed_read_only() {
                    ui.place(*rect, egui::Button::new("").sense(egui::Sense::hover()));
                    continue;
                }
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
                    } else if state.circuit_state.reversible_trace_at(*row, *col).is_some() {
                        // Identity expands to an empty step that can still be inspected.
                        messages.push(Message::SelectGateForEditing(*row, *col));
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
        let input = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(450., 350.))),
            ..Default::default()
        };
        let frame = ctx.run(input, |ctx| {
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
    fn header_hint_names_the_estimate_scope_and_actual_budget() {
        let mark = Some(StepMarker { availability: StepAvailability::Partial, required_bytes: Some(8192) });
        let hint = budget_hint("Inspect all wires after step 3".into(), mark, Some(1024), false);
        assert!(hint.contains("Fallback workspace estimate at this step: 8 KiB"));
        assert!(hint.contains("Budget per connected group: 1 KiB"));
        let fold = budget_hint("Expand steps 2–3".into(), mark, Some(1024), true);
        assert!(fold.contains("Largest fallback workspace estimate across marked steps: 8 KiB"));
        assert_eq!(budget_hint("Inspect".into(), None, Some(1024), false), "Inspect");
    }

    #[test]
    fn column_labels_show_unknown_partial_and_unmarked_steps_including_folds() {
        let ctx = egui::Context::default();
        let mut state = AppState::default();
        let grid = &mut state.circuit_state;
        grid.walkthrough_steps.insert(2, StepMarker { availability: StepAvailability::Unavailable, required_bytes: Some(4096) });
        grid.walkthrough_steps.insert(3, StepMarker { availability: StepAvailability::Partial, required_bytes: Some(8192) });
        let labels = header_labels(&ctx, &mut state);
        for label in ["1", "2 ?", "4 KiB", "3 *", "8 KiB", "4"] {
            assert!(labels.iter().any(|s| s == label), "missing {label}: {labels:?}");
        }
        state.circuit_state.toggle_fold(2, 3);
        let labels = header_labels(&ctx, &mut state);
        assert!(labels.iter().any(|s| s == "2–3 *"));
        assert!(labels.iter().any(|s| s == "8 KiB"));
        assert!(!labels.iter().any(|s| s == "4 KiB"));
        state.circuit_state.walkthrough_steps.insert(3, StepMarker { availability: StepAvailability::Unavailable, required_bytes: None });
        let labels = header_labels(&ctx, &mut state);
        assert!(labels.iter().any(|s| s == "2–3 ?"));
        assert!(labels.iter().any(|s| s == "size ?"));
        state.circuit_state.walkthrough_steps.clear();
        assert!(header_labels(&ctx, &mut state).iter().any(|s| s == "2–3"));
    }
}
