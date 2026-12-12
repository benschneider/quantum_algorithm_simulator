use crate::components::{
    circuit_controls, circuit_grid, gate_palette, json_editor_panel, layout_panel,
};
use crate::messages::Message;
use crate::state::{ui_state::CentralPanelTab, AppState};

/// The `central_panel` module is responsible for rendering the main content of
/// the application. This includes the circuit grid, the JSON editor, and the
/// controls for switching between them.
///
/// The central panel is the largest and most complex part of the UI. It is
/// composed of several smaller components, each of which is responsible for
/// a specific part of the UI.
pub fn render(state: &mut AppState, ctx: &egui::Context, messages: &mut Vec<Message>) {
    #[cfg(not(target_arch = "wasm32"))]
    crate::state::molecular_history::with_display_page(state, |state| draw_render(state, ctx, messages));
    #[cfg(target_arch = "wasm32")]
    draw_render(state, ctx, messages);
}

fn draw_render(state: &mut AppState, ctx: &egui::Context, messages: &mut Vec<Message>) {
    egui::CentralPanel::default().show(ctx, |ui| {
        ui.horizontal(|ui| {
            ui.selectable_value(
                &mut state.ui_state.active_central_tab,
                CentralPanelTab::Circuit,
                "Circuit",
            );
            ui.selectable_value(
                &mut state.ui_state.active_central_tab,
                CentralPanelTab::Layout,
                "Layout",
            );
            if ui
                .selectable_value(
                    &mut state.ui_state.active_central_tab,
                    CentralPanelTab::Molecule,
                    "Experiments",
                )
                .clicked()
            {
                state.ui_state.open_experiments();
            }
            if ui
                .selectable_value(
                    &mut state.ui_state.active_central_tab,
                    CentralPanelTab::JsonEditor,
                    "JSON",
                )
                .clicked()
            {
                messages.push(Message::UpdateJsonFromCircuit);
            }
        });
        ui.separator();

        if state.ui_state.active_central_tab != CentralPanelTab::Molecule {
            circuit_controls::circuit_controls(ui, state, messages);
        }
        if let Some(error) = &state.ui_state.error_message {
            ui.colored_label(ui.visuals().error_fg_color, error);
        }
        match state.ui_state.active_central_tab {
            CentralPanelTab::Molecule => {
                egui::ScrollArea::vertical()
                    .id_salt("molecule_workspace")
                    .show(ui, |ui| {
                        if state.ui_state.molecule.show(ui) {
                            messages.push(Message::EditMoleculeCircuit);
                        }
                    });
            }
            CentralPanelTab::Circuit => {
                circuit_grid::walkthrough_status(ui, state);
                // Small circuits take their natural height. Larger circuits scroll
                // independently, leaving at least a third of the workspace for tools.
                ui.spacing_mut().scroll.floating = false;
                let grid_height = ui.available_height() * 2.0 / 3.0;
                let grid_scroll = egui::ScrollArea::both().id_salt("circuit_grid_viewport");
                #[cfg(not(target_arch = "wasm32"))]
                let grid_scroll = if std::mem::take(&mut state.circuit_state.molecular_history.scroll_to_selection) {
                    let step = state.ui_state.current_timestep;
                    let (folds, _) = state.circuit_state.grid_folds();
                    let hidden: usize = folds.iter().take_while(|(start, _)| *start < step)
                        .map(|(start, end)| step.min(*end) - start).sum();
                    grid_scroll.horizontal_scroll_offset((step.saturating_sub(hidden + 2) * 48) as f32)
                } else { grid_scroll };
                grid_scroll
                    .max_height(grid_height)
                    .min_scrolled_height(0.0)
                    .auto_shrink([false, true])
                    .show_viewport(ui, |ui, viewport| {
                        ui.shrink_clip_rect(viewport.translate(ui.min_rect().min.to_vec2()));
                        circuit_grid::circuit_grid(
                            state,
                            ui,
                            messages,
                            state.ui_state.current_timestep,
                        );
                    });
                ui.add_space(6.0);
                egui::ScrollArea::vertical()
                    .id_salt("circuit_tools")
                    .show(ui, |ui| {
                        let width = ui.available_width().min(660.0);
                        detail_panel(ui, "Gates", width, false, |ui| {
                            gate_palette::gate_palette(state, ui, messages);
                        });
                        ui.add_space(6.0);
                        if !state.ui_state.inspector_floating {
                            let width = layout_width(ui, state).min(660.0);
                            detail_panel(ui, "Inspector", width, true, |ui| inspector(ui, state, messages));
                        }
                    });
            }
            CentralPanelTab::Layout if state.ui_state.inspector_floating => {
                if ui.button("Dock Inspector here").clicked() {
                    state.ui_state.inspector_floating = false;
                }
            }
            CentralPanelTab::Layout => {
                egui::ScrollArea::vertical()
                    .id_salt("layout_workspace")
                    .show(ui, |ui| {
                        ui.set_width(layout_width(ui, state));
                        layout_panel::show(ui, state, messages);
                    });
            }
            CentralPanelTab::JsonEditor => {
                egui::ScrollArea::both().show(ui, |ui| {
                    json_editor_panel::json_editor_panel(state, ui, messages);
                });
            }
        }
    });
    if state.ui_state.inspector_floating {
        let screen = ctx.screen_rect();
        let mut open = true;
        egui::Window::new("Inspector")
            .id(egui::Id::new("floating_circuit_inspector"))
            .default_pos(screen.min + egui::vec2(12.0, 125.0))
            .default_size(screen.size() * egui::vec2(0.78, 0.68))
            .min_size(egui::vec2(230.0, 160.0).min(screen.size() * 0.85))
            .resizable(true)
            .vscroll(true)
            .open(&mut open)
            .show(ctx, |ui| inspector(ui, state, messages));
        if !open {
            state.ui_state.inspector_floating = false;
        }
    }
    gate_palette::show_qft_builder(ctx, state, messages);
    gate_palette::show_reversible_builder(ctx, state, messages);
}

fn inspector(ui: &mut egui::Ui, state: &mut AppState, messages: &mut Vec<Message>) {
    layout_panel::show(ui, state, messages);
    if let Some(experiment) = &state.ui_state.experiment {
        ui.separator();
        ui.strong(experiment.title());
        let step = state.ui_state.current_timestep;
        if experiment.show_context(ui, step, state.simulation_state.quantum_state.as_ref()) {
            messages.push(Message::SelectTimestep(step));
        }
    }
}

fn layout_width(ui: &egui::Ui, state: &AppState) -> f32 {
    let mut width = ui
        .available_rect_before_wrap()
        .intersect(ui.clip_rect())
        .width();
    if state.ui_state.show_results_window && ui.ctx().screen_rect().width() >= 920.0 {
        width = (width - 380.0).max(280.0).min(width);
    }
    width
}

fn detail_panel(
    ui: &mut egui::Ui,
    title: &str,
    width: f32,
    default_open: bool,
    contents: impl FnOnce(&mut egui::Ui),
) {
    let frame = egui::Frame::group(ui.style());
    let inner_width = (width - frame.total_margin().sum().x).max(1.0);
    frame.show(ui, |ui| {
        ui.set_width(inner_width);
        egui::CollapsingHeader::new(egui::RichText::new(title).heading())
            .id_salt(title)
            .default_open(default_open)
            .show_unindented(ui, contents);
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use CentralPanelTab::{Circuit, JsonEditor, Layout, Molecule};

    #[test]
    fn navigation_stays_in_place_across_tabs_at_both_editor_widths() {
        for width in [420., 1280.] {
            let ctx = egui::Context::default();
            let mut state = AppState::default();
            let mut first = None;
            for tab in [Circuit, Layout, Molecule, JsonEditor, Circuit] {
                state.ui_state.active_central_tab = tab;
                let frame = ctx.run(
                    egui::RawInput {
                        screen_rect: Some(egui::Rect::from_min_size(
                            egui::Pos2::ZERO,
                            egui::vec2(width, 720.),
                        )),
                        ..Default::default()
                    },
                    |ctx| render(&mut state, ctx, &mut Vec::new()),
                );
                let position = |label| {
                    frame.shapes.iter().find_map(|shape| match &shape.shape {
                        egui::Shape::Text(text) if text.galley.text() == label => Some(text.pos),
                        _ => None,
                    })
                };
                assert_eq!(position("Gates").is_some(), tab == Circuit);
                assert_eq!(position("Inspector").is_some(), tab == Circuit);
                assert_eq!(position("Open Layout").is_some(), tab == Circuit);
                assert_eq!(position("Arrange by interactions").is_some(), matches!(tab, Circuit | Layout));
                assert_eq!(position("Edit layout").is_some(), tab == Layout);
                if tab == Circuit {
                    assert!(position("q0").unwrap().y < position("Gates").unwrap().y);
                    assert!(position("Gates").unwrap().y < position("Inspector").unwrap().y);
                }
                let tabs =
                    ["Circuit", "Layout", "Experiments", "JSON"].map(|label| position(label).unwrap());
                assert_eq!(tabs, *first.get_or_insert(tabs), "width {width} in {tab:?}");
            }
        }
    }
}
