//! Route native history navigation before ordinary messages address the live window.
use super::simulation_handler;
use crate::{
    messages::Message,
    state::{simulation_state::WalkthroughReadout, AppState, SimulationState},
};

fn live(state: &mut AppState) {
    let history = &mut state.circuit_state.molecular_history;
    if history.view.take().is_some() {
        state.simulation_state = history.live_readout.take().unwrap_or_default();
        state.ui_state.selected_gate_for_editing = None;
        state.ui_state.show_gate_editor_window = false;
    }
}

fn restore(state: &mut AppState) {
    live(state);
    let cs = &mut state.circuit_state;
    if let Some(original) = cs.molecular_history.original.take() {
        cs.circuit = original;
        cs.num_qubits = cs.circuit.num_qubits;
        cs.num_timesteps = cs.circuit.steps.len();
        cs.open_molecular_column = None;
        cs.clear_folds();
        cs.reversible_traces.clear();
        cs.modular_block_cache = None;
        cs.inferred_check_regions = None;
        cs.wide_buffer_estimate = None;
        state.ui_state.current_timestep = 0;
        state.ui_state.selected_gate_for_editing = None;
        state.ui_state.show_gate_editor_window = false;
        state.ui_state.next_playback_step_at = None;
        state.simulation_state = Default::default();
    }
    cs.molecular_history.clear();
    state.molecular_run = Default::default();
    state.ui_state.error_message = None;
}

fn inspect(state: &mut AppState, step: usize, row: Option<usize>) {
    state.molecular_run.stop();
    state.ui_state.next_playback_step_at = None;
    let cs = &mut state.circuit_state;
    let budget = state
        .ui_state
        .active_walkthrough_budget_bytes()
        .unwrap_or_default();
    match cs.molecular_history.show(step) {
        Ok(p) => {
            cs.molecular_history.scroll_to_selection = row.is_none();
            if row.is_some() {
                cs.open_molecular_column = Some(step);
            }
            cs.molecular_history
                .live_readout
                .get_or_insert_with(|| std::mem::take(&mut state.simulation_state));
            state.simulation_state = SimulationState::from_walkthrough(WalkthroughReadout {
                wire_one: p,
                budget_bytes: budget,
                ..Default::default()
            });
            state.ui_state.selected_gate_for_editing =
                row.map(|q| (q, step - cs.molecular_history_page_start()));
            state.ui_state.show_gate_editor_window = row.is_some();
            state.ui_state.error_message = None;
        }
        Err(e) => state.ui_state.error_message = Some(e),
    }
}

pub(super) fn intercept(state: &mut AppState, msg: &Message, changes_circuit: bool) -> bool {
    use Message::*;
    let cs = &state.circuit_state;
    let archived = cs.molecular_history.evicted > 0;
    let viewing = cs.recorded_page_visible();
    let offset = cs.display_column_offset();
    match msg {
        InspectMolecularHistory(step) => inspect(state, *step, None),
        ReturnToMolecularRun => live(state),
        RestoreMolecularInput => {
            restore(state);
            simulation_handler::refresh_walkthrough_steps(state);
        }
        RunSimulation => {
            live(state);
            return false;
        }
        ReadInspectorStep(step) | SelectTimestep(step) if viewing || archived => {
            inspect(state, offset + step, None);
        }
        InspectLayoutSite { wire, step } if viewing || archived => {
            state.ui_state.selected_layout_wire = Some(*wire);
            inspect(state, offset + step, None);
        }
        SelectGateForEditing(row, col)
            if viewing || (archived && offset + col < cs.recorded_molecular_steps()) =>
        {
            inspect(state, offset + col + 1, Some(*row));
        }
        TogglePlayback(_) if archived || viewing => {
            state.ui_state.error_message =
                Some("Use the recorded column control to inspect streamed gates.".into());
        }
        UpdateJsonFromCircuit if archived || viewing => {
            if let Some(original) = &cs.molecular_history.original {
                let data = quantsim_core::circuit::CircuitData::from(original.clone());
                if let Ok(json) = serde_json::to_string_pretty(&data) {
                    state.ui_state.circuit_json_string = json;
                }
            }
        }
        // The loader validates the replacement before releasing the recording.
        LoadTemplate(_) | UpdateCircuitFromJson(_) | EditMoleculeCircuit | EditWaterCircuit
            if cs.molecular_history.original.is_some() =>
        {
            if matches!(msg, LoadTemplate(_)) {
                super::menu_bar_handler::handle_menu_bar_message(state, msg.clone(), &mut []);
            } else {
                super::json_editor_handler::handle_json_editor_message(
                    state,
                    msg.clone(),
                    &mut Vec::new(),
                );
            }
            if state.circuit_state.molecular_history.original.is_none() {
                simulation_handler::refresh_walkthrough_steps(state);
            }
        }
        NewCircuit
        | SetWalkthroughBudgetBytes(_)
        | SetWalkthroughBudgetKiB(_)
        | SetGroupedBufferLimit(_)
            if archived || viewing =>
        {
            restore(state);
            return false;
        }
        SaveSection | DeleteSection | SaveLayout | SetQubitRole { .. } if archived || viewing => {
            state.ui_state.error_message =
                Some("Restore the editable input before changing a streamed circuit.".into());
        }
        _ if changes_circuit && (archived || viewing) => {
            state.ui_state.error_message =
                Some("Restore the editable input before changing a streamed circuit.".into());
        }
        _ => {
            if changes_circuit
                || matches!(
                    msg,
                    SetWalkthroughBudgetBytes(_)
                        | SetWalkthroughBudgetKiB(_)
                        | SetGroupedBufferLimit(_)
                        | SetQubitRole { .. }
                )
            {
                state.circuit_state.molecular_history.clear();
            }
            return false;
        }
    }
    true
}
