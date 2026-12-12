pub(crate) mod molecular_expansion;
pub(crate) mod molecular_run;
use crate::{
    messages::Message,
    state::{circuit_state::ReversibleTrace, AppState},
};
use quantsim_core::{
    circuits::reversible::{ReversibleTable, BLOCK_NAME},
    types::Operation,
};

pub fn handle_circuit_grid_message(
    state: &mut AppState,
    message: Message,
    _messages: &mut Vec<Message>,
) {
    match message {
        Message::InsertReversibleFunction {
            after_step,
            wires,
            outputs,
        } => {
            if let Err(error) = insert_reversible_block(state, after_step, wires, outputs) {
                state.ui_state.error_message = Some(error);
            }
        }
        Message::ExpandReversibleFunction { row, column } => {
            expand_reversible_block(state, row, column)
        }
        Message::ExpandMolecularEvolution { row, column } => {
            if let Err(error) = molecular_expansion::expand(state, row, column) {
                state.ui_state.error_message = Some(error);
            }
        }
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
            state.circuit_state.retime_reversible_traces(after_step, 0, added);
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

fn insert_reversible_block(
    state: &mut AppState,
    after_step: usize,
    wires: Vec<u32>,
    outputs: Vec<usize>,
) -> Result<(), String> {
    let table = ReversibleTable::new(outputs)?;
    let op = table.operation(&wires)?;
    let circuit = &mut state.circuit_state.circuit;
    if wires.iter().any(|&q| q as usize >= circuit.num_qubits) {
        return Err("Choose wires within this circuit.".into());
    }
    circuit.insert_annotated_steps(after_step, vec![vec![op]], BLOCK_NAME.into(), String::new())?;
    if let Some(draft) = &mut state.ui_state.layout_draft {
        draft.insert_columns(after_step, 1);
    }
    state.circuit_state.num_timesteps = circuit.steps.len();
    state
        .circuit_state
        .retime_reversible_traces(after_step, 0, 1);
    state.circuit_state.retime_folds(after_step, 0, 1);
    inspect_inserted_gate(state, after_step, wires[0] as usize);
    Ok(())
}

fn expand_reversible_block(state: &mut AppState, row: usize, column: usize) {
    let Some(step) = state.circuit_state.circuit.steps.get(column) else {
        return;
    };
    let Some((index, op)) = step
        .iter()
        .enumerate()
        .find(|(_, op)| op.qubits.iter().any(|&q| q as usize == row))
    else {
        return;
    };
    let Some(table) = ReversibleTable::from_operation(op) else {
        return;
    };
    let wires = op.qubits.to_vec();
    let Ok(gates) = table.expand(&wires) else {
        return;
    };
    let first_wire = gates[0].first().map_or(wires[0], |op| op.qubits[0]) as usize;
    let trace = ReversibleTrace {
        start: column,
        wires,
        table,
        gates: gates.clone(),
        checked_outputs: Default::default(),
    };
    replace_with_gates(state, column, index, gates, first_wire, 0);
    state.circuit_state.reversible_traces.push(trace);
}

fn expand_modular_block(state: &mut AppState, column: usize) {
    let circuit = &state.circuit_state.circuit;
    let Some(block) = quantsim_core::circuits::inspect_modular_block(circuit, column) else {
        return;
    };
    let Some(expansion) = block.expansion() else {
        return;
    };
    let Some(index) = circuit.steps[column]
        .iter()
        .position(|op| op.qubits.contains(&(block.control as u32)))
    else {
        return;
    };
    let first_wire = expansion[0][0].qubits[0] as usize;
    replace_with_gates(state, column, index, expansion, first_wire, 0);
}

fn replace_with_gates(
    state: &mut AppState,
    column: usize,
    index: usize,
    mut expansion: Vec<Vec<Operation>>,
    first_wire: usize,
    spectator_column: usize,
) {
    let ops = &mut state.circuit_state.circuit.steps[column];
    ops.remove(index);
    expansion[spectator_column].append(ops);
    replace_column(state, column, expansion);
    inspect_inserted_gate(state, column, first_wire);
}

fn replace_column(state: &mut AppState, column: usize, expansion: Vec<Vec<Operation>>) {
    let added = expansion.len() - 1;
    state.circuit_state.retime_reversible_traces(column, 1, expansion.len());
    let circuit = &mut state.circuit_state.circuit;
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
    state.circuit_state.retime_folds(column, 1, added + 1);
}

fn inspect_inserted_gate(state: &mut AppState, column: usize, first_wire: usize) {
    if state.circuit_state.group_molecular_gates {
        state.circuit_state.open_molecular_column = Some(state.circuit_state.display_column_offset() + column + 1);
    }
    state.circuit_state.refresh_fold_labels(column + 1);
    let ui = &mut state.ui_state;
    ui.section_editor = None;
    ui.qft_draft = None;
    ui.reversible_draft = None;
    ui.placement_mode = crate::state::PlacementMode::Idle;
    ui.selected_gate = None;
    ui.selected_gate_for_editing = Some((first_wire, column));
    ui.show_gate_editor_window = true;
    state.simulation_state = Default::default();
    super::simulation_handler::read_step_in_place(state, column + 1);
}

#[cfg(test)]
mod tests {
    use crate::{messages::Message, QCSimApp};

    #[test]
    fn every_three_bit_input_matches_the_inspector_after_each_expanded_gate() {
        // Add one modulo eight on q1–q3. Keep q0 high to catch wire-order mistakes.
        let outputs = [1, 2, 3, 4, 5, 6, 7, 0];
        let address = |value: usize| (value << 1) | 1;
        for (input, &output) in outputs.iter().enumerate() {
            let mut app = QCSimApp::default();
            app.handle_message(Message::ChangeQubits(4));
            let mut basis = vec![nalgebra::Complex::default(); 16];
            basis[address(input)].re = 1.;
            app.handle_message(Message::ApplyInitialStateFromEditor(basis));
            app.handle_message(Message::InsertReversibleFunction {
                after_step: 0,
                wires: vec![1, 2, 3],
                outputs: outputs.to_vec(),
            });
            assert_eq!(
                app.state.simulation_state.populated_indices,
                [address(output)]
            );
            app.handle_message(Message::ExpandReversibleFunction { row: 1, column: 0 });
            let trace = &app.state.circuit_state.reversible_traces[0];
            let depth = trace.gates.len();
            assert_eq!(depth, 3);
            assert_eq!(trace.values_after(input, 0), input);
            assert_eq!(trace.values_after(input, depth), output);
            for step in 0..=depth {
                app.handle_message(Message::ReadInspectorStep(step));
                let expected =
                    app.state.circuit_state.reversible_traces[0].values_after(input, step);
                let state = app.state.simulation_state.quantum_state.as_ref().unwrap();
                for (index, amplitude) in state.state_vector.iter().enumerate() {
                    let target = nalgebra::Complex::new(f32::from(index == address(expected)), 0.);
                    assert_eq!(
                        *amplitude, target,
                        "input {input}, step {step}, index {index}"
                    );
                }
            }
        }
    }

    #[test]
    fn reversible_block_tracks_real_native_columns_and_preserves_disjoint_work() {
        use quantsim_core::types::{Gate, Operation};
        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(
            r#"{"num_qubits":4,"steps":[[{"id":"H","qubits":[0]}],[{"id":"X","qubits":[3]}]]}"#
                .into(),
        ));
        // A reversible increment on nonadjacent q0 and q2, with q0 the low bit.
        let outputs = vec![1, 2, 3, 0];
        app.handle_message(Message::InsertReversibleFunction {
            after_step: 1,
            wires: vec![0, 2],
            outputs: outputs.clone(),
        });
        assert_eq!(app.state.ui_state.error_message, None);
        let spectator = Operation::new(Gate::H, vec![1], vec![]);
        let circuit = &mut app.state.circuit_state.circuit;
        circuit.steps[1].insert(0, spectator.clone());
        let reference = circuit.run_readout_prefix(3).final_state_vector.unwrap();
        app.handle_message(Message::ExpandReversibleFunction { row: 2, column: 1 });
        let state = &app.state.circuit_state;
        let trace = state.reversible_trace_at(0, 1).unwrap();
        assert!(state.reversible_trace_at(1, 1).is_none());
        assert_eq!(trace.gates.len(), 2);
        for (input, &output) in outputs.iter().enumerate() {
            assert_eq!(trace.values_after(input, 0), input);
            // Carry into q2 before flipping q0.
            let after_carry = if input & 1 != 0 { input ^ 2 } else { input };
            assert_eq!(trace.values_after(input, 1), after_carry);
            assert_eq!(trace.values_after(input, 2), output);
        }
        assert_eq!(state.circuit.steps[1][1], spectator);
        assert_eq!(state.circuit.sections[0].end, 3);
        assert_eq!(
            state
                .circuit
                .run_readout_prefix(4)
                .final_state_vector
                .unwrap(),
            reference
        );

        // Inserting another block before this one retimes its trace.
        app.handle_message(Message::InsertReversibleFunction {
            after_step: 0,
            wires: vec![3],
            outputs: vec![1, 0],
        });
        app.handle_message(Message::ExpandReversibleFunction { row: 3, column: 0 });
        assert!(app.state.circuit_state.reversible_trace_at(3, 0).is_some());
        assert!(app.state.circuit_state.reversible_trace_at(0, 2).is_some());
        app.handle_message(Message::DeleteGate(0, 2));
        assert!(app.state.circuit_state.reversible_trace_at(0, 3).is_none());
        assert!(app.state.circuit_state.reversible_trace_at(3, 0).is_some());
    }

    #[test]
    fn reversible_identity_keeps_a_selectable_empty_step_and_invalid_tables_leave_it_intact() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::SetWalkthroughBudgetKiB(Some(0)));
        app.handle_message(Message::InsertReversibleFunction {
            after_step: 0,
            wires: vec![1],
            outputs: vec![0, 1],
        });
        app.handle_message(Message::ExpandReversibleFunction { row: 1, column: 0 });
        let state = &app.state.circuit_state;
        assert!(state.circuit.steps[0].is_empty());
        assert_eq!(app.state.ui_state.current_timestep, 1);
        assert_eq!(app.state.ui_state.selected_gate_for_editing, Some((1, 0)));
        assert_eq!(
            state.reversible_trace_at(1, 0).unwrap().values_after(1, 1),
            1
        );
        assert!(app.state.simulation_state.walkthrough.is_some());
        let old = state.circuit.steps.clone();
        for (after_step, wires, outputs) in [
            (0, vec![0], vec![0, 0]),
            (0, vec![2], vec![1, 0]),
            (12, vec![0], vec![0, 1]),
        ] {
            app.handle_message(Message::InsertReversibleFunction {
                after_step,
                wires,
                outputs,
            });
            assert!(app.state.ui_state.error_message.is_some());
            assert_eq!(app.state.circuit_state.circuit.steps, old);
        }
    }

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
