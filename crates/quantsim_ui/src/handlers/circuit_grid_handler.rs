use crate::{messages::Message, state::AppState};

pub fn handle_circuit_grid_message(
    state: &mut AppState,
    message: Message,
    _messages: &mut Vec<Message>,
) {
    match message {
        Message::ExpandModularBlock { column } => expand_modular_block(state, column),
        Message::InsertQft {
            after_step,
            first_wire,
            width,
        } => {
            let added = match state
                .circuit_state
                .circuit
                .insert_qft(after_step, first_wire, width)
            {
                Ok(added) => added,
                Err(error) => {
                    state.ui_state.error_message = Some(error);
                    return;
                }
            };
            state.circuit_state.num_timesteps = state.circuit_state.circuit.steps.len();
            state.circuit_state.clear_folds();
            super::simulation_handler::invalidate_edited_gate(state, after_step);
            let ui = &mut state.ui_state;
            if let (Some(draft), Some(layout)) =
                (&mut ui.layout_draft, &state.circuit_state.circuit.layout)
            {
                draft.check_regions.clone_from(&layout.check_regions);
            }
            if ui.current_timestep > after_step {
                ui.current_timestep += added;
            }
            if let Some((_, column)) = &mut ui.selected_gate_for_editing {
                if *column >= after_step {
                    *column += added;
                }
            }
            ui.section_editor = None;
            ui.placement_mode = crate::state::ui_state::PlacementMode::Idle;
            ui.selected_gate = None;
            ui.error_message = None;
        }
        Message::PlaceGate(gate, row, col) => {
            if state.circuit_state.place_gate(gate, row, col) {
                super::simulation_handler::invalidate_edited_gate(state, col);
            }
        }
        Message::PlaceMultiQubitGate(gate, qubits, col) => {
            if state
                .circuit_state
                .place_multi_qubit_gate(gate, qubits, col)
            {
                super::simulation_handler::invalidate_edited_gate(state, col);
            }
        }
        Message::MoveGate(from_row, from_col, to_row, to_col) => {
            if state
                .circuit_state
                .move_gate(from_row, from_col, to_row, to_col)
            {
                super::simulation_handler::invalidate_edited_gate(state, from_col.min(to_col));
            }
        }
        Message::DeleteGate(row, col) => {
            if state.circuit_state.delete_gate(row, col).is_some() {
                super::simulation_handler::invalidate_edited_gate(state, col);
            }
        }
        Message::SelectGateForEditing(row, col) => {
            if state.ui_state.experiment.is_some() && state.ui_state.current_timestep != col + 1 {
                super::simulation_handler::read_step_in_place(state, col + 1);
            }
            state.ui_state.selected_gate_for_editing = Some((row, col));
            state.ui_state.placement_mode = crate::state::ui_state::PlacementMode::Idle;
            state.ui_state.show_gate_editor_window = true;
        }
        _ => {} //panic!("Unhandled message in circuit grid handler: {:?}", message); }
    }
}

fn expand_modular_block(state: &mut AppState, column: usize) {
    let circuit = &mut state.circuit_state.circuit;
    let Some(block) = quantsim_core::circuits::inspect_modular_block(circuit, column) else {
        return;
    };
    let Some(mut expansion) = block.expansion() else {
        return;
    };
    let first_wire = expansion[0][0].qubits[0] as usize;
    let added = expansion.len() - 1;
    // Only the verified multiplication uses its control in this column.
    // Keep parallel spectator operations at their original timestep.
    let ops = &mut circuit.steps[column];
    ops.retain(|op| !op.qubits.contains(&(block.control as u32)));
    expansion[0].append(ops);
    circuit.steps.splice(column..=column, expansion);
    state.circuit_state.num_timesteps = circuit.steps.len();

    // Sections and check regions use inclusive, one-based timestep ranges.
    let step = column + 1;
    let expand_range = |start: &mut usize, end: &mut usize| {
        if *start > step {
            *start += added;
        }
        if *end >= step {
            *end += added;
        }
    };
    for section in &mut circuit.sections {
        expand_range(&mut section.start, &mut section.end);
    }
    let ui = &mut state.ui_state;
    for layout in circuit.layout.iter_mut().chain(&mut ui.layout_draft) {
        for region in &mut layout.check_regions {
            expand_range(&mut region.start, &mut region.end);
        }
    }
    ui.section_editor = None;
    ui.qft_draft = None;
    ui.placement_mode = crate::state::PlacementMode::Idle;
    ui.selected_gate = None;
    ui.selected_gate_for_editing = Some((first_wire, column));
    ui.show_gate_editor_window = true;
    state.circuit_state.expand_folded_step(step, added);
    state.simulation_state = Default::default();
    super::simulation_handler::read_step_in_place(state, step);
}

#[cfg(test)]
mod tests {
    use crate::{messages::Message, QCSimApp};

    #[test]
    fn expanding_a_modulo_15_block_preserves_its_context_and_reads_the_first_native_gate() {
        use quantsim_core::circuit::{CheckBasis, CheckRegion, QubitLayout};
        use quantsim_core::types::{Gate, Operation};

        for (column, length) in [(1, 9), (2, 6)] {
            let mut app = QCSimApp::default();
            app.handle_message(Message::LoadTemplate("period_finding_15.json".into()));
            let circuit = &mut app.state.circuit_state.circuit;
            let step = column + 1;
            let old_depth = circuit.steps.len();
            let spectator = Operation::new(Gate::X, vec![8], vec![]);
            circuit.steps[column].insert(0, spectator.clone());
            let mut layout = QubitLayout::line(circuit.num_qubits);
            layout.check_regions.push(CheckRegion {
                basis: CheckBasis::Z,
                wires: vec![4, 5],
                start: step,
                end: step,
            });
            circuit.layout = Some(layout.clone());
            app.state.ui_state.layout_draft = Some(layout);
            let reference = circuit
                .run_readout_prefix(old_depth)
                .final_state_vector
                .unwrap();

            app.handle_message(Message::RunSimulation);
            app.handle_message(Message::SetWalkthroughBudgetKiB(Some(1)));
            app.state.ui_state.show_results_window = false;
            app.state.ui_state.next_playback_step_at = Some(1.);
            app.handle_message(Message::ExpandModularBlock { column });
            let ui = &app.state.ui_state;
            assert_eq!(ui.error_message, None);
            assert!(ui.next_playback_step_at.is_none());
            assert_eq!(ui.current_timestep, step);
            assert!(ui.show_gate_editor_window);
            assert!(!ui.show_results_window);
            let walk = app.state.simulation_state.walkthrough.as_ref().unwrap();
            assert_eq!(walk.first_skipped_step, None);
            assert!((walk.wire_one[8].unwrap() - 0.75).abs() < 1e-6);
            assert!(app.state.simulation_state.quantum_state.is_none());

            let circuit = &app.state.circuit_state.circuit;
            assert_eq!(
                ui.selected_gate_for_editing,
                Some((circuit.steps[column][0].qubits[0] as usize, column))
            );
            assert_eq!(circuit.steps[column][0].id, Gate::CX);
            assert_eq!(circuit.steps[column][1], spectator);
            assert_eq!(
                app.state.circuit_state.num_timesteps,
                old_depth + length - 1
            );
            assert_eq!(
                (circuit.sections[1].start, circuit.sections[1].end),
                (2, 3 + length - 1)
            );
            assert_eq!(circuit.sections[2].start, 4 + length - 1);
            for layout in [&circuit.layout, &ui.layout_draft] {
                let region = &layout.as_ref().unwrap().check_regions[0];
                assert_eq!((region.start, region.end), (step, step + length - 1));
            }
            let expanded = circuit.steps.clone();
            app.handle_message(Message::ExpandModularBlock { column });
            assert_eq!(app.state.circuit_state.circuit.steps, expanded);
            app.handle_message(Message::ReadInspectorStep(step + length - 1));
            let walk = app.state.simulation_state.walkthrough.as_ref().unwrap();
            assert_eq!(walk.first_skipped_step.is_some(), column == 2);
            assert!((walk.wire_one[8].unwrap() - 0.75).abs() < 1e-6);
            app.handle_message(Message::SetWalkthroughBudgetKiB(None));
            app.handle_message(Message::RunSimulation);
            assert_eq!(
                app.state
                    .simulation_state
                    .quantum_state
                    .as_ref()
                    .unwrap()
                    .state_vector
                    .as_slice(),
                reference
            );
        }
    }

    #[test]
    fn inserting_a_full_width_qft_preserves_the_following_gate_and_allows_phase_edits() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(
            r#"{"num_qubits":64,"steps":[[{"id":"X","qubits":[59]}],[{"id":"H","qubits":[0]}]]}"#
                .into(),
        ));
        app.handle_message(Message::RunSimulation);
        app.handle_message(Message::SelectGateForEditing(0, 1));
        app.handle_message(Message::InsertQft {
            after_step: 1,
            first_wire: 0,
            width: 64,
        });
        assert_eq!(app.state.ui_state.error_message, None);
        assert_eq!(app.state.circuit_state.num_timesteps, 130);
        assert_eq!(app.state.ui_state.current_timestep, 130);
        assert_eq!(app.state.ui_state.selected_gate_for_editing, Some((0, 129)));
        assert!(!app.state.simulation_state.has_readout());
        let section = app.state.circuit_state.circuit.section_at(2).unwrap();
        assert_eq!(
            (section.label.as_str(), section.start, section.end),
            ("QFT", 2, 129)
        );

        // The original trailing H makes the lowest Fourier phase measurable on q0.
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        let expected = (std::f64::consts::PI / 32.0).sin().powi(2);
        let actual = app.state.simulation_state.wire_one_probabilities[0];
        assert!((f64::from(actual) - expected).abs() < 1e-6);

        app.handle_message(Message::SelectGateForEditing(59, 5));
        app.handle_message(Message::UpdateGateAngle(1.0 / 3.0));
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        assert!((app.state.simulation_state.wire_one_probabilities[0] - 0.25).abs() < 1e-6);
    }
}
