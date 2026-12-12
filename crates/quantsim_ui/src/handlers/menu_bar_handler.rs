use super::json_editor_handler::load_circuit_json;
use crate::state::ui_state::{CentralPanelTab, LayoutView, StackCamera};
use crate::{messages::Message, state::AppState};
use quantsim_core::mps_ladder::CutOrder;

pub fn handle_menu_bar_message(state: &mut AppState, message: Message, _messages: &mut [Message]) {
    match message {
        Message::LoadTemplate(template_name) => {
            if let Some((name, json)) = state
                .template_circuits
                .iter()
                .find(|(name, _)| name == &template_name)
            {
                let content =
                    if json.is_empty() && quantsim_core::circuits::is_compiled_template(name) {
                        quantsim_core::circuits::get_circuit(name)
                            .expect("registered compiled template")
                    } else {
                        json.clone()
                    };
                load_circuit_json(state, content);
                let ui = &mut state.ui_state;
                if ui.error_message.is_none() {
                    match template_name.as_str() {
                        "ising_chain_1000.json"
                        | "ghz_workspace_bridge.json"
                        | "hubbard_dimer_quench.json"
                        | "butterfly_scrambler_32.json"
                        | "ruthenium_barrier_full.qpe.json"
                        | "ruthenium_ii_full.qpe.json"
                        | "ruthenium_ii_iii_full.qpe.json"
                        | "sycamore_sampling_53.json" => {
                            ui.active_central_tab = CentralPanelTab::Circuit;
                            ui.layout_view = LayoutView::Follow;
                            let default_bytes = if template_name == "ising_chain_1000.json" {
                                180 * 1024
                            } else {
                                1024 * 1024
                            };
                            ui.lesson_walkthrough_budget_bytes =
                                Some(Some(ui.walkthrough_budget_bytes.unwrap_or(default_bytes)));
                            if template_name.ends_with(".qpe.json") {
                                super::simulation_handler::read_step_in_place(state, 1);
                            } else {
                                super::simulation_handler::handle_simulation_message(
                                    state,
                                    Message::SelectTimestep(1),
                                    &mut [],
                                );
                            }
                        }
                        "sycamore_echo_53.json"
                        | "sycamore_patch_16.json"
                        | "ring_interferometer_8.json"
                        | "tree_ghz_7.json" => {
                            ui.active_central_tab = CentralPanelTab::Layout;
                            ui.layout_view = LayoutView::Plane;
                            if template_name == "sycamore_patch_16.json" {
                                ui.cut_order = CutOrder::PairedColumns;
                                ui.cut_left_sites = None;
                            }
                        }
                        "sycamore_53.json" => {
                            ui.active_central_tab = CentralPanelTab::Layout;
                            ui.layout_view = LayoutView::Stack;
                            ui.stack_camera = StackCamera {
                                yaw: -32.0,
                                pitch: 45.0,
                            };
                        }
                        _ if ui.active_central_tab == CentralPanelTab::Layout
                            && state.circuit_state.circuit.layout.is_none() =>
                        {
                            ui.active_central_tab = CentralPanelTab::Circuit;
                        }
                        _ => {}
                    }
                }
            }
        }
        Message::SaveCircuit => {
            // Logic to save the current circuit
        }
        Message::ToggleInfoWindow => {
            state.ui_state.show_info_window = !state.ui_state.show_info_window;
        }
        Message::ToggleAboutWindow => {
            state.ui_state.show_about_window = !state.ui_state.show_about_window;
        }
        Message::ToggleTutorialWindow => {
            state.ui_state.show_tutorial_window = true;
        }
        _ => {
            // Handle other menu bar messages if needed
        }
    }
}

#[cfg(test)]
mod showcase_tests;

#[cfg(test)]
mod sycamore_sampling_tests;

#[cfg(test)]
mod hubbard_tests;

#[cfg(test)]
mod butterfly_tests;

#[cfg(test)]
mod budget_coverage_tests;

#[cfg(test)]
mod ruthenium_tests;
