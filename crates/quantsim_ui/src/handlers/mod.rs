#[cfg(not(target_arch = "wasm32"))]
mod molecular_history;
pub mod circuit_controls_handler;
pub mod circuit_grid_handler;
pub mod gate_palette_handler;
pub mod info_panel_handler;
pub mod initial_state_editor_handler;
pub mod json_editor_handler;
pub mod menu_bar_handler;
pub mod new_circuit_handler;
pub(crate) mod playback;
pub mod simulation_handler;

use crate::{messages::Message, state::AppState};

/// The `handle_message` function is the central message handler for the
/// application. It takes a message and the current application state, and
/// then delegates the message to the appropriate handler based on the
/// message type.
///
/// This function is the core of the application's logic. It is where all
/// state changes are initiated.
pub fn handle_message(state: &mut AppState, message: Message, messages: &mut Vec<Message>) {
    // Readout actions borrow the authored circuit. Other messages can edit
    // it, including parameter changes that preserve every vector length.
    if !matches!(
        message,
        Message::RunSimulation
            | Message::ResolveMissingWires
            | Message::StopResolvingWires
            | Message::SetGroupedBufferLimit(_)
            | Message::SetWalkthroughBudgetKiB(_)
            | Message::SetWalkthroughBudgetBytes(_)
            | Message::SelectTimestep(_)
            | Message::ReadInspectorStep(_)
            | Message::InspectLayoutSite { .. }
            | Message::SimulationResultsPageChanged(_)
            | Message::TogglePlayback(_)
            | Message::ToggleCircuitFold { .. }
            | Message::ToggleMolecularGateGroup { .. }
    ) {
        state.circuit_state.wide_buffer_estimate = None;
        state.circuit_state.inferred_check_regions = None;
        state.circuit_state.modular_block_cache = None;
    }
    let refresh_walkthrough = matches!(
        message,
        Message::NewCircuit
            | Message::LoadTemplate(_)
            | Message::EditMoleculeCircuit
            | Message::EditWaterCircuit
            | Message::ChangeQubits(_)
            | Message::ChangeTimesteps(_)
            | Message::CircuitDimensionsChanged { .. }
            | Message::InsertReversibleFunction { .. }
            | Message::ExpandReversibleFunction { .. }
            | Message::ExpandMolecularEvolution { .. }
            | Message::ExpandModularBlock { .. }
            | Message::InsertQft { .. }
            | Message::PlaceGate(..)
            | Message::PlaceMultiQubitGate(..)
            | Message::MoveGate(..)
            | Message::DeleteGate(..)
            | Message::UpdateGateAngle(_)
            | Message::UpdateGateParameter(_, _)
            | Message::SwapControlAndTarget
            | Message::UpdateCircuitFromJson(_)
            | Message::ApplyInitialStateFromEditor(_)
            | Message::ResetInitialState
    );
    if refresh_walkthrough || matches!(message, Message::RunSimulation) {
        simulation_handler::resolve_wires::pause(state);
    }
    #[cfg(not(target_arch = "wasm32"))]
    if molecular_history::intercept(state, &message, refresh_walkthrough) { return; }
    if refresh_walkthrough || matches!(message,
        Message::SetWalkthroughBudgetBytes(_) | Message::SetWalkthroughBudgetKiB(_)
        | Message::SetGroupedBufferLimit(_) | Message::SetQubitRole { .. }
    ) {
        state.molecular_run = Default::default();
    } else if matches!(message,
        Message::CancelMolecularExpansion | Message::SelectGateForEditing(_, _)
        | Message::ToggleMolecularGateGroup { .. }
        | Message::TogglePlayback(_) | Message::SelectTimestep(_)
        | Message::ReadInspectorStep(_) | Message::InspectLayoutSite { .. }
    ) {
        state.molecular_run.stop();
    }
    #[cfg(not(target_arch = "wasm32"))]
    if refresh_walkthrough && !matches!(message, Message::ExpandMolecularEvolution { .. }) {
        state.molecular_expansion = None;
    }
    if matches!(
        message,
        Message::RunSimulation
            | Message::SelectTimestep(_)
            | Message::ReadInspectorStep(_)
            | Message::InspectLayoutSite { .. }
            | Message::SetWalkthroughBudgetKiB(_)
            | Message::SetWalkthroughBudgetBytes(_)
            | Message::LoadTemplate(_)
            | Message::ChangeQubits(_)
            | Message::ChangeTimesteps(_)
            | Message::CircuitDimensionsChanged { .. }
            | Message::InsertReversibleFunction { .. }
            | Message::ExpandReversibleFunction { .. }
            | Message::ExpandMolecularEvolution { .. }
            | Message::ExpandModularBlock { .. }
            | Message::InsertQft { .. }
            | Message::PlaceGate(..)
            | Message::PlaceMultiQubitGate(..)
            | Message::MoveGate(..)
            | Message::DeleteGate(..)
            | Message::UpdateGateAngle(_)
            | Message::UpdateGateParameter(_, _)
            | Message::SwapControlAndTarget
            | Message::EditMoleculeCircuit
            | Message::EditWaterCircuit
            | Message::UpdateCircuitFromJson(_)
            | Message::ApplyInitialStateFromEditor(_)
            | Message::ResetInitialState
    ) {
        state.ui_state.next_playback_step_at = None;
    }
    match message {
        Message::ResolveMissingWires => simulation_handler::resolve_wires::start(state),
        Message::StopResolvingWires => simulation_handler::resolve_wires::pause(state),
        #[cfg(not(target_arch = "wasm32"))]
        Message::InspectMolecularHistory(_) | Message::ReturnToMolecularRun | Message::RestoreMolecularInput => unreachable!("handled by history navigation"),
        Message::CancelMolecularExpansion => {
            #[cfg(not(target_arch = "wasm32"))]
            { state.molecular_expansion = None; }
        }
        Message::SetWalkthroughBudgetKiB(kib) => set_walkthrough_budget(
            state, kib.map(|n| n.saturating_mul(1024)),
        ),
        Message::ToggleMolecularGateGroup { first, last } => {
            let open = &mut state.circuit_state.open_molecular_column;
            *open = if open.is_some_and(|s| (first..=last).contains(&s)) { None } else { Some(first) };
        }
        Message::ToggleCircuitFold { start, end } => state.circuit_state.toggle_fold(start, end),
        Message::SetWalkthroughBudgetBytes(bytes) => set_walkthrough_budget(state, bytes),
        Message::SetGroupedBufferLimit(mib) => {
            let limit = mib.map(|n| n.min(u64::MAX >> 20));
            if limit != state.ui_state.grouped_buffer_limit_mib {
                state.ui_state.grouped_buffer_limit_mib = limit;
                state.simulation_state = Default::default();
            }
        }
        Message::ReadInspectorStep(step) => simulation_handler::read_step_in_place(state, step),
        Message::TogglePlayback(now) => playback::toggle(state, now),
        Message::NewCircuit => new_circuit_handler::new_circuit_handler(state),
        Message::LoadTemplate(_)
        | Message::SaveCircuit
        | Message::ToggleInfoWindow
        | Message::ToggleAboutWindow
        | Message::ToggleTutorialWindow => {
            menu_bar_handler::handle_menu_bar_message(state, message, messages)
        }
        Message::RunSimulation if state.molecular_run.has_progress()
            || state.circuit_state.circuit.steps.iter().flatten().any(|op| op.evolution.is_some()) => {
            #[cfg(not(target_arch = "wasm32"))]
            { state.molecular_expansion = None; }
            state.ui_state.show_gate_editor_window = false;
            state.molecular_run.start();
            circuit_grid_handler::molecular_run::advance(state);
        }
        Message::RunSimulation
        | Message::SelectTimestep(_)
        | Message::InspectLayoutSite { .. }
        | Message::SimulationResultsPageChanged(_) => {
            simulation_handler::handle_simulation_message(state, message, messages)
        }
        Message::ChangeQubits(_)
        | Message::SetQubitRole { .. }
        | Message::ChangeTimesteps(_)
        | Message::SaveSection
        | Message::SaveLayout
        | Message::DeleteSection
        | Message::CircuitDimensionsChanged { .. } => {
            circuit_controls_handler::handle_circuit_controls_message(state, message, messages)
        }
        Message::SelectGate(_)
        | Message::OpenGateEditor(_)
        | Message::OpenCustomGateEditor(_)
        | Message::UpdateCustomGateEditorValue { .. }
        | Message::MakeCustomGateMatrixUnitary
        | Message::SaveCustomGateMatrix
        | Message::CloseCustomGateEditor => {
            gate_palette_handler::handle_gate_palette_message(state, message, messages)
        }
        Message::InsertReversibleFunction { .. }
        | Message::ExpandReversibleFunction { .. }
        | Message::ExpandMolecularEvolution { .. }
        | Message::ExpandModularBlock { .. }
        | Message::InsertQft { .. }
        | Message::PlaceGate(_, _, _)
        | Message::PlaceMultiQubitGate(_, _, _)
        | Message::MoveGate(_, _, _, _)
        | Message::DeleteGate(_, _)
        | Message::SelectGateForEditing(_, _) => {
            circuit_grid_handler::handle_circuit_grid_message(state, message, messages)
        }
        Message::UpdateGateAngle(_) | Message::UpdateGateParameter(_, _) | Message::SwapControlAndTarget => {
            info_panel_handler::handle_info_panel_message(state, message, messages)
        }
        Message::UpdateJsonFromCircuit
        | Message::EditMoleculeCircuit
        | Message::EditWaterCircuit
        | Message::UpdateCircuitFromJson(_)
        | Message::CopyJsonToClipboard
        | Message::FormatJson => {
            json_editor_handler::handle_json_editor_message(state, message, messages)
        }
        Message::ToggleInitialStateEditor
        | Message::ApplyInitialStateFromEditor(_)
        | Message::ResetInitialState
        | Message::InitialStateEditorPageChanged(_) => {
            initial_state_editor_handler::handle_initial_state_editor_message(
                state, message, messages,
            )
        }
    }
    if refresh_walkthrough {
        simulation_handler::refresh_walkthrough_steps(state);
    }
}

fn set_walkthrough_budget(state: &mut AppState, bytes: Option<u64>) {
    if state.ui_state.active_walkthrough_budget_bytes() == bytes {
        return;
    }
    state.ui_state.set_active_walkthrough_budget_bytes(bytes);
    state.simulation_state = Default::default();
    state.ui_state.error_message = None;
    if bytes.is_some() {
        simulation_handler::read_step_in_place(state, state.ui_state.current_timestep);
    }
    simulation_handler::refresh_walkthrough_steps(state);
}
