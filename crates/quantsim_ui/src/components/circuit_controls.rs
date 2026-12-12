use crate::messages::Message;
use crate::state::ui_state::{CentralPanelTab, SectionDraft};
use crate::state::AppState;
use egui::widgets::DragValue;

/// Renders the circuit controls, which include the "Run" button, qubit and
/// timestep controls, and the timestep slider.
///
/// # Arguments
///
/// * `ui` - The `egui` user interface.
/// * `state` - The application state.
/// * `messages` - A vector of messages to be sent to the application.
pub fn circuit_controls(ui: &mut egui::Ui, state: &mut AppState, messages: &mut Vec<Message>) {
    let circuit_view = state.ui_state.active_central_tab == CentralPanelTab::Circuit;
    ui.horizontal_wrapped(|ui| {
        if state.molecular_run.active {
            if ui.button("Stop ■").clicked() { messages.push(Message::CancelMolecularExpansion); }
        } else if ui.button("Run ▶").clicked() {
            messages.push(Message::RunSimulation);
        }
        show_memory_estimate(ui, state, messages);

        ui.separator();

        if let Some(column) = state.circuit_state.open_molecular_column {
            if circuit_view && ui.button("Collapse gate group").clicked() {
                messages.push(Message::ToggleMolecularGateGroup { first: column, last: column });
            }
        }

        #[cfg(not(target_arch = "wasm32"))]
        if state.circuit_state.molecular_history.evicted != 0 || state.circuit_state.recorded_page_visible() {
            let last = state.circuit_state.recorded_molecular_steps();
            let mut column = state.circuit_state.inspected_molecular_step().unwrap_or(last);
            ui.label("Recorded column");
            if ui.add(egui::Slider::new(&mut column, 1..=last.max(1))).changed() {
                messages.push(Message::InspectMolecularHistory(column));
            }
            if ui.add_enabled(column > 1, egui::Button::new("Previous step")).clicked() {
                messages.push(Message::InspectMolecularHistory(column - 1));
            }
            if ui.add_enabled(column < last, egui::Button::new("Next step")).clicked() {
                messages.push(Message::InspectMolecularHistory(column + 1));
            }
            if state.circuit_state.recorded_page_visible() && ui.button("Return to live").clicked() {
                messages.push(Message::ReturnToMolecularRun);
            }
            if !state.molecular_run.active && ui.button("Restore editable input")
                .on_hover_text("Close this recording and restore the circuit as it was when Run began.").clicked() {
                messages.push(Message::RestoreMolecularInput);
            }
            return;
        }

        let mut num_qubits = state.circuit_state.num_qubits;
        ui.label("Qubits:");
        if ui
            .add(DragValue::new(&mut num_qubits).range(1..=usize::MAX))
            .changed()
        {
            messages.push(Message::ChangeQubits(num_qubits));
        }

        let mut num_timesteps = state.circuit_state.num_timesteps;
        ui.label("Timesteps:");
        if ui
            .add(
                DragValue::new(&mut num_timesteps)
                    .range(1..=state.circuit_state.num_timesteps.max(1000))
                    .clamp_existing_to_range(false),
            )
            .changed()
        {
            messages.push(Message::ChangeTimesteps(num_timesteps));
        }

        let mut current_timestep = state.ui_state.current_timestep;
        if ui
            .add(
                egui::Slider::new(&mut current_timestep, 0..=state.circuit_state.num_timesteps)
                    .text("Timestep"),
            )
            .changed()
        {
            messages.push(Message::SelectTimestep(current_timestep));
        }
        let last_step = state.circuit_state.circuit.steps.len();
        if ui
            .add_enabled(current_timestep > 0, egui::Button::new("Previous step"))
            .clicked()
        {
            messages.push(Message::SelectTimestep(current_timestep - 1));
        }
        let playback_label = if state.ui_state.next_playback_step_at.is_some() {
            "Pause"
        } else {
            "Play"
        };
        if ui
            .add_enabled(last_step > 0, egui::Button::new(playback_label))
            .on_hover_text("Advance one timestep every two seconds, or pause playback")
            .clicked()
        {
            messages.push(Message::TogglePlayback(ui.input(|i| i.time)));
        }
        if ui
            .add_enabled(current_timestep < last_step, egui::Button::new("Next step"))
            .clicked()
        {
            messages.push(Message::SelectTimestep(current_timestep + 1));
        }
        if circuit_view
            && ui
                .add_enabled(last_step > 0, egui::Button::new("Sections"))
                .clicked()
        {
            let step = current_timestep.clamp(1, last_step);
            let existing = state.circuit_state.circuit.section_at(step);
            state.ui_state.section_editor = Some(SectionDraft::new(step, existing));
        }
    });

    if state.molecular_run.waiting() {
        ui.label(format!("Expanding column {} from the molecular integrals…", state.circuit_state.display_column_offset() + state.ui_state.current_timestep + 1));
    } else if let Some(status) = &state.molecular_run.status {
        ui.label(status);
    }
    if circuit_view {
        super::section_editor::show(ui.ctx(), state, messages);
    }
}

const MIB: u64 = 1 << 20;
pub(crate) const DEFAULT_WARNING_MIB: u64 = if cfg!(target_arch = "wasm32") {
    64
} else {
    128
};

pub(super) fn workspace_size(bytes: u64) -> String {
    if bytes < 1024 {
        format!("{bytes} B")
    } else if bytes < MIB {
        format!("{} KiB", bytes.div_ceil(1024))
    } else if bytes < 1 << 30 {
        format!("{} MiB", bytes.div_ceil(MIB))
    } else {
        let order = bytes.ilog2() / 10;
        let unit = ["GiB", "TiB", "PiB", "EiB"][(order - 3) as usize];
        let tenths = (10 * u128::from(bytes)).div_ceil(1u128 << (10 * order));
        if tenths.is_multiple_of(10) {
            format!("{} {unit}", tenths / 10)
        } else {
            format!("{}.{} {unit}", tenths / 10, tenths % 10)
        }
    }
}

const BUDGET_UNITS: [&str; 7] = ["B", "KiB", "MiB", "GiB", "TiB", "PiB", "EiB"];

/// Use an exact unit for an editable allocation limit. Estimates can round up.
pub(super) fn budget_size(bytes: u64) -> String {
    let unit = if bytes == 0 { 0 } else { bytes.trailing_zeros() / 10 };
    format!("{} {}", bytes >> (10 * unit), BUDGET_UNITS[unit as usize])
}

fn parse_budget_size(text: &str) -> Option<u64> {
    let text = text.trim();
    let split = text.find(|c: char| !c.is_ascii_digit()).unwrap_or(text.len());
    let count: u64 = text[..split].parse().ok()?;
    let suffix = text[split..].trim();
    let unit = if suffix.is_empty() {
        0
    } else {
        BUDGET_UNITS.iter().position(|unit| unit.eq_ignore_ascii_case(suffix))?
    };
    count.checked_mul(1 << (10 * unit))
}

fn ram_label(bytes: Option<u64>, warning_mib: u64) -> (String, bool) {
    let Some(bytes) = bytes else {
        return ("Simulation RAM estimate unavailable".into(), false);
    };
    let mut label = if bytes == u64::MAX {
        "Est. simulation RAM ≥ 16 EiB".into()
    } else {
        format!("Est. simulation RAM {}", workspace_size(bytes))
    };
    let above = u128::from(bytes) > u128::from(warning_mib) * u128::from(MIB);
    if above {
        label.push_str(&format!(" · above {warning_mib} MiB warning level"));
    }
    (label, above)
}

fn show_memory_estimate(ui: &mut egui::Ui, state: &mut AppState, messages: &mut Vec<Message>) {
    // eframe saves egui's persisted data on both web and native.
    let id = egui::Id::new("ram_warning_mib");
    let mut warning_mib = ui
        .data_mut(|data| data.get_persisted(id))
        .unwrap_or(DEFAULT_WARNING_MIB);
    state.molecular_history_warning_mib = warning_mib;
    let (label, above) = if let Some(bytes) = state.ui_state.active_walkthrough_budget_bytes() {
        (format!("Walkthrough · {} per group", budget_size(bytes)), false)
    } else {
        let (mut label, above) = ram_label(
            crate::state::memory_estimate::displayed_peak_bytes(state),
            warning_mib,
        );
        if let Some(mib) = state.ui_state.grouped_buffer_limit_mib {
            label.push_str(&format!(" · grouped limit {mib} MiB"));
        }
        (label, above)
    };
    let mut text = egui::RichText::new(label);
    if above {
        text = text.color(ui.visuals().warn_fg_color).strong();
    }
    egui::ComboBox::from_id_salt("ram_warning_menu")
        .selected_text(text)
        .close_behavior(egui::PopupCloseBehavior::CloseOnClickOutside)
        .show_ui(ui, |ui| {
            ui.set_width((ui.ctx().screen_rect().width() - 40.0).clamp(1.0, 300.0));
            ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Wrap);
            let mut budget = state.ui_state.active_walkthrough_budget_bytes();
            let mut walkthrough = budget.is_some();
            if ui.checkbox(&mut walkthrough, "Budgeted walkthrough").changed() {
                budget = walkthrough.then_some(1024);
            }
            if let Some(bytes) = &mut budget {
                ui.horizontal(|ui| {
                    ui.label("Workspace per group");
                    ui.add(DragValue::new(bytes)
                        .range(0..=u64::MAX)
                        .update_while_editing(false)
                        .custom_formatter(|value, _| budget_size(value as u64))
                        .custom_parser(|text| parse_budget_size(text).map(|n| n as f64)))
                        .on_hover_text("Enter a whole number such as 32 B, 1 KiB or 10 GiB. A number without a unit is in bytes.");
                });
                if let Some(walk) = &state.simulation_state.walkthrough {
                    let known = walk.wire_one.iter().flatten().count();
                    let total = walk.wire_one.len();
                    let estimate = walk.required_bytes.map(workspace_size).unwrap_or_else(|| "unknown".into());
                    let label = if known == total { "estimated workspace" } else { "fallback workspace estimate" };
                    ui.label(format!("Step {} · {known}/{total} wires · {label} {estimate}", state.circuit_state.display_column_offset() + state.ui_state.current_timestep));
                }

                ui.label("This budget covers numerical workspace per group. A red ? means all wire readouts are unavailable. An amber * means some are unavailable. Normal Run can use other compact solvers.");
            }
            if budget != state.ui_state.active_walkthrough_budget_bytes() {
                messages.push(Message::SetWalkthroughBudgetBytes(budget));
            }
            if budget.is_some() {
                return;
            }
            ui.separator();
            ui.horizontal(|ui| {
                ui.label("Warn above");
                if ui
                    .add(
                        DragValue::new(&mut warning_mib)
                            .range(0..=u64::MAX / MIB)
                            .suffix(" MiB"),
                    )
                    .changed()
                {
                    ui.data_mut(|data| data.insert_persisted(id, warning_mib));
                }
            });
            if state.indexed_phase_workspace(state.circuit_state.circuit.steps.len()).is_some() {
                ui.label("Full Run keeps the phase index and calculates amplitudes as you page or plot them.");
            } else if let Some(count) = crate::state::CircuitState::dense_amplitude_count(state.circuit_state.num_qubits) {
                ui.label(format!("Full Run includes all {count} basis amplitudes and the Results buffers."));
            }
            ui.label("Budgeted walkthrough limits workspace per group and marks steps with missing wire probabilities.");
            ui.separator();
            let mut limit = state.ui_state.grouped_buffer_limit_mib;
            let mut enabled = limit.is_some();
            if ui.checkbox(&mut enabled, "Limit grouped buffers").changed() {
                limit = enabled.then_some(DEFAULT_WARNING_MIB);
            }
            if let Some(mib) = &mut limit {
                ui.horizontal(|ui| {
                    ui.label("Grouped buffer limit");
                    ui.add(DragValue::new(mib).range(0..=u64::MAX / MIB).suffix(" MiB"));
                });
                ui.label("A run stops at the gate that would exceed this limit. It covers dense factors held together during grouped evolution. The RAM estimate includes other buffers.");
            }
            if limit != state.ui_state.grouped_buffer_limit_mib {
                messages.push(Message::SetGroupedBufferLimit(limit));
            }
            if let Some(limit) = state.circuit_state.wide_buffer_estimate.and_then(|e| e.replay_factor_limit_mib) {
                let effective = state.ui_state.grouped_buffer_limit_mib.map_or(limit, |user| limit.min(user));
                ui.label(format!("Run may discard the MPS trial and replay this circuit. The estimate allows for the larger stage. Replay can use up to {effective} MiB of grouped factor buffers."));
            }
            ui.separator();
            ui.collapsing("Estimate MPS cap", |ui| {
                let circuit = &state.circuit_state.circuit;
                match quantsim_core::mps_ladder::circuit_bound(circuit) {
                    Ok(bound) => {
                        let rank = &bound.uniform_cap;
                        let cap = if rank.bits() > 64 && rank.count_ones() == 1 {
                            format!("2^{}", rank.bits() - 1)
                        } else {
                            rank.to_string()
                        };
                        ui.strong(format!("Sufficient bond cap  {cap}")).on_hover_text(
                            "This upper bound avoids bond truncation in exact arithmetic.",
                        );
                        let payload = match u64::try_from(&bound.tensor_bytes) {
                            Ok(bytes) if bytes < 1024 => format!("{bytes} bytes"),
                            Ok(bytes) if bytes < MIB => format!("{} KiB", bytes.div_ceil(1024)),
                            Ok(bytes) => format!("{} MiB", bytes.div_ceil(MIB)),
                            Err(_) => "at least 16 EiB".into(),
                        };
                        ui.label(format!("Retained tensor upper bound  {payload}"));
                        ui.label(format!(
                            "Each column pairs wire j with wire j + {}.",
                            circuit.num_qubits / 2
                        ));
                        ui.label("A smaller cap may suffice for this input. Factorization needs extra workspace.");
                    }
                    Err(reason) => {
                        ui.label(reason);
                    }
                }
                ui.weak("The ladder experiment sets a bond cap. Ordinary editor runs use uncapped evolution to numerical precision.");
            });
        })
        .response
        .on_hover_text(
            "Estimated major buffers for a full run. Click for memory settings and the ladder bond-cap estimate.",
        );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn editable_budget_round_trips_whole_bytes_and_binary_units() {
        for bytes in [0, 1, 32, 63, 64, 1023, 1024, 1025, 180 * 1024, MIB, 10 << 30, u64::MAX] {
            assert_eq!(parse_budget_size(&budget_size(bytes)), Some(bytes));
        }
        assert_eq!(parse_budget_size("32"), Some(32));
        assert_eq!(parse_budget_size(" 64 b "), Some(64));
        assert_eq!(parse_budget_size("1KiB"), Some(1024));
        assert_eq!(parse_budget_size("10 GiB"), Some(10 << 30));
        for invalid in ["", "-1 B", "1 kb", "KiB", "16 EiB"] {
            assert_eq!(parse_budget_size(invalid), None);
        }
    }

    #[test]
    fn ram_menu_applies_byte_input_to_the_current_fourier_step() {
        use egui::{Event, Key, Modifiers, PointerButton, Pos2, RawInput};
        use crate::QCSimApp;

        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("fourier_wave_50.json".into()));
        app.handle_message(Message::SetWalkthroughBudgetKiB(Some(1)));
        app.handle_message(Message::SelectTimestep(5));
        let ctx = egui::Context::default();
        let frame = |app: &mut QCSimApp, events| {
            let mut messages = vec![];
            let output = ctx.run(RawInput {
                events,
                screen_rect: Some(egui::Rect::from_min_size(Pos2::ZERO, egui::vec2(600., 400.))),
                ..Default::default()
            }, |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    show_memory_estimate(ui, &mut app.state, &mut messages);
                });
            });
            for message in messages { app.handle_message(message); }
            output.shapes.into_iter().filter_map(|s| match s.shape {
                egui::Shape::Text(t) => Some((t.galley.text().to_owned(), t.visual_bounding_rect().center())),
                _ => None,
            }).collect::<Vec<_>>()
        };
        let click = |app: &mut QCSimApp, label: &str| {
            frame(app, vec![]);
            let pos = frame(app, vec![]).into_iter()
                .find(|(text, _)| text == label).unwrap_or_else(|| panic!("Missing {label}")).1;
            for pressed in [true, false] {
                frame(app, vec![Event::PointerMoved(pos), Event::PointerButton {
                    pos, button: PointerButton::Primary, pressed, modifiers: Modifiers::NONE,
                }]);
            }
        };
        click(&mut app, "Walkthrough · 1 KiB per group");
        click(&mut app, "1 KiB");
        let enter_budget = |app: &mut QCSimApp, text: &str| {
            frame(app, vec![]);
            frame(app, vec![Event::Text(text.into())]);
            frame(app, vec![Event::Key {
                key: Key::Enter, physical_key: None, pressed: true, repeat: false, modifiers: Modifiers::NONE,
            }]);
            frame(app, vec![]);
        };
        enter_budget(&mut app, "63 B");
        assert_eq!(app.state.ui_state.active_walkthrough_budget_bytes(), Some(63));
        let walk = app.state.simulation_state.walkthrough.as_ref().unwrap();
        assert_eq!(walk.wire_one.iter().flatten().count(), 0);
        assert_eq!(walk.required_bytes, Some(64));
        click(&mut app, "63 B");
        enter_budget(&mut app, "10 GiB");
        assert_eq!(app.state.ui_state.active_walkthrough_budget_bytes(), Some(10 << 30));
        assert!(app.state.simulation_state.walkthrough.as_ref().unwrap()
            .wire_one.iter().all(Option::is_some));
    }

    #[test]
    fn ram_warning_compares_exact_bytes_and_handles_unavailable_estimates() {
        assert!(!ram_label(Some(4 * MIB), 4).1);
        assert!(ram_label(Some(4 * MIB + 1), 4).1);
        assert!(!ram_label(Some(4 * MIB + 1), 5).1);
        assert!(ram_label(Some(u64::MAX), u64::MAX / MIB).1);
        assert!(ram_label(Some(u64::MAX), 64).0.contains("≥ 16 EiB"));
        assert!(ram_label(Some((3 << 30) + 1), 64).0.contains("3.1 GiB"));
        assert!(ram_label(None, 64).0.contains("unavailable"));
    }
}
