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
        if ui.button("Run ▶").clicked() {
            messages.push(Message::RunSimulation);
        }
        show_memory_estimate(ui, state, messages);

        ui.separator();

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

    if circuit_view {
        super::section_editor::show(ui.ctx(), state, messages);
    }
}

const MIB: u64 = 1 << 20;
const DEFAULT_WARNING_MIB: u64 = if cfg!(target_arch = "wasm32") {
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
    let (label, above) = if let Some(kib) = state.ui_state.active_walkthrough_budget() {
        (format!("Walkthrough · {kib} KiB per group"), false)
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
            let mut budget = state.ui_state.active_walkthrough_budget();
            let mut walkthrough = budget.is_some();
            if ui.checkbox(&mut walkthrough, "Budgeted walkthrough").changed() {
                budget = walkthrough.then_some(1);
            }
            if let Some(kib) = &mut budget {
                ui.horizontal(|ui| {
                    ui.label("Workspace per group");
                    ui.add(DragValue::new(kib).range(1..=u64::MAX / 1024).suffix(" KiB"));
                });
                ui.label("Run or step to see P(1) for each wire. The budget covers estimated numerical workspace per connected group. A red ? marks a step with no available wire readouts. An amber * marks a step with some unavailable readouts.");
            }
            if budget != state.ui_state.active_walkthrough_budget() {
                messages.push(Message::SetWalkthroughBudgetKiB(budget));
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
            ui.label("This warning estimates major simulation buffers. Peak process memory also includes the app, allocator and runtime. You can run above this level.");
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
