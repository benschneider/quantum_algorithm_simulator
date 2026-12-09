use crate::{messages::Message, state::AppState};

pub fn handle_info_panel_message(
    state: &mut AppState,
    message: Message,
    _messages: &mut [Message],
) {
    let message = match message {
        Message::UpdateGateAngle(angle) => Message::UpdateGateParameter(0, angle),
        other => other,
    };
    match message {
        Message::UpdateGateParameter(index, new_angle) => {
            if let Some((row, col)) = state.ui_state.selected_gate_for_editing {
                let circuit = &mut state.circuit_state.circuit;
                if let Some(op) = circuit
                    .steps
                    .get_mut(col)
                    .and_then(|step| step.iter_mut().find(|op| op.qubits.contains(&(row as u32))))
                {
                    let count = circuit.registry.get_meta(&op.id).map_or(0, |meta| meta.parameter_labels().len());
                    if op.matrix.is_some() || index >= count {
                        return;
                    }
                    let value = quantsim_core::core::types::Param::Scalar(new_angle as f32);
                    if op.params.get(index) == Some(&value) {
                        return;
                    }
                    if op.params.len() < count {
                        op.params.resize(count, quantsim_core::core::types::Param::Scalar(0.0));
                    }
                    op.params[index] = value;
                    super::simulation_handler::invalidate_edited_gate(state, col);
                }
            }
        }
        Message::SwapControlAndTarget => {
            if let Some((row, col)) = state.ui_state.selected_gate_for_editing {
                if let Some(op) = state
                    .circuit_state
                    .circuit
                    .steps
                    .get_mut(col)
                    .and_then(|step| step.iter_mut().find(|op| op.qubits.contains(&(row as u32))))
                {
                    if matches!(op.controlled_action(), Some(([_], _, _))) {
                        op.qubits.swap(0, 1);
                        super::simulation_handler::invalidate_edited_gate(state, col);
                    }
                }
            }
        }
        _ => {
            //log::warn!("Unhandled message in info panel handler: {:?}", message);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::QCSimApp;
    use quantsim_core::types::{Gate, Param};

    #[test]
    fn placed_fsim_exposes_both_parameters_and_edits_them_independently() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::PlaceMultiQubitGate(Gate::FSim, vec![0, 1], 0));
        let op = &app.state.circuit_state.circuit.steps[0][0];
        assert_eq!(op.params.as_slice(), &[Param::Scalar(0.0), Param::Scalar(0.0)]);
        app.handle_message(Message::SelectGateForEditing(0, 0));
        app.handle_message(Message::UpdateGateParameter(1, 0.4));
        app.handle_message(Message::UpdateGateAngle(1.5));
        let op = &app.state.circuit_state.circuit.steps[0][0];
        assert_eq!(op.params.as_slice(), &[Param::Scalar(1.5), Param::Scalar(0.4)]);
    }
}
