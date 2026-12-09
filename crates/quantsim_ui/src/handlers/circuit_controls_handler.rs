use crate::{
    messages::Message,
    state::{AppState, CircuitState, InitialStateEditorState},
};

pub fn handle_circuit_controls_message(
    state: &mut AppState,
    message: Message,
    _messages: &mut Vec<Message>,
) {
    match message {
        Message::ChangeQubits(new_qubits) => {
            if !resize_wires(state, new_qubits) {
                return;
            }
            state
                .circuit_state
                .circuit
                .steps
                .resize(state.circuit_state.num_timesteps, Vec::new());
        }
        Message::SetQubitRole { row, role } => {
            if let Some(wire) = state.circuit_state.circuit.qubit_roles.get_mut(row) {
                if *wire != role {
                    *wire = role;
                    state.simulation_state.modular = None;
                    state.circuit_state.clear_folds();
                }
                state.simulation_state.ancilla_register =
                    crate::components::results_panel::ancilla_register(
                        &state.circuit_state.circuit,
                        state.simulation_state.quantum_state.as_ref(),
                    );
            }
        }
        Message::ChangeTimesteps(new_timesteps) => {
            resize_steps(state, new_timesteps);
        }
        Message::SaveLayout => {
            if let Some(draft) = &state.ui_state.layout_draft {
                if draft.validate(state.circuit_state.num_qubits).is_ok() {
                    state.circuit_state.circuit.layout = state.ui_state.layout_draft.take();
                }
            }
        }
        Message::SaveSection => {
            if let Some(draft) = &mut state.ui_state.section_editor {
                let mut section = draft.section.clone();
                section.automatic = false;
                match state
                    .circuit_state
                    .circuit
                    .set_section(draft.original_start, section)
                {
                    Ok(()) => {
                        state.circuit_state.clear_folds();
                        state.ui_state.section_editor = None;
                    }
                    Err(error) => draft.error = Some(error),
                }
            }
        }
        Message::DeleteSection => {
            if let Some(start) = state
                .ui_state
                .section_editor
                .take()
                .and_then(|draft| draft.original_start)
            {
                state.circuit_state.circuit.remove_section(start);
                state.circuit_state.clear_folds();
            }
        }
        Message::CircuitDimensionsChanged {
            num_qubits,
            num_timesteps,
        } => {
            if !resize_wires(state, num_qubits) {
                return;
            }
            resize_steps(state, num_timesteps);
            state.initial_state_editor_state =
                InitialStateEditorState::from_circuit(&state.circuit_state.circuit);
        }
        _ => {}
    }
}

fn resize_steps(state: &mut AppState, count: usize) {
    if count != state.circuit_state.num_timesteps {
        state.circuit_state.clear_folds();
    }
    if count < state.circuit_state.num_timesteps {
        state.circuit_state.reversible_traces.retain(|trace| {
            trace.start + trace.gates.len() <= count
        });
        state.ui_state.section_editor = None;
    }
    state.circuit_state.num_timesteps = count;
    let circuit = &mut state.circuit_state.circuit;
    circuit.steps.resize(count, Vec::new());
    circuit.trim_sections();
    for layout in circuit
        .layout
        .iter_mut()
        .chain(&mut state.ui_state.layout_draft)
    {
        layout.trim_check_regions(count);
    }
    if state.ui_state.current_timestep > count {
        state.ui_state.current_timestep = count;
        state.simulation_state = Default::default();
    }
}

fn resize_wires(state: &mut AppState, count: usize) -> bool {
    if count > CircuitState::MAX_DENSE_QUBITS && state.circuit_state.circuit.initial_state.is_some()
    {
        state.ui_state.error_message = Some(format!(
            "Reset the explicit input in Settings → Set Initial State before resizing to {count} qubits."
        ));
        return false;
    }
    if count != state.circuit_state.num_qubits {
        if let Err(error) = state.circuit_state.circuit.resize_wires(count) {
            state.ui_state.error_message = Some(error);
            return false;
        }
        state.circuit_state.clear_folds();
        state.simulation_state = Default::default();
        state.circuit_state.reversible_traces.retain(|trace| {
            trace.wires.iter().all(|&q| (q as usize) < count)
        });
        state.ui_state.clear_experiment_context();
        state.ui_state.current_timestep = 0;
        state.ui_state.error_message = None;
        state.ui_state.layout_draft = None;
        if count > CircuitState::MAX_DENSE_QUBITS {
            state.initial_state_editor_state = InitialStateEditorState::new(count);
        }
        state.ui_state.selected_layout_wire = state
            .ui_state
            .selected_layout_wire
            .filter(|&wire| wire < count);
    }
    state.circuit_state.num_qubits = count;
    true
}
