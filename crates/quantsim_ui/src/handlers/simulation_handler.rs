pub(crate) mod budget_walkthrough;
pub(crate) mod resolve_wires;

use crate::state::circuit_state::StepMarker;
use crate::{
    messages::Message,
    state::{AppState, CircuitState, SimulationState},
};
use quantsim_core::core::circuit::{Circuit, ValidationError};
use quantsim_core::core::engine::QuantumState;

/// Screen as many leading steps as the preview work limit allows. Later steps
/// and groups requiring trial evolution supply their results when visited.
pub(super) fn refresh_walkthrough_steps(state: &mut AppState) {
    let editor = &mut state.circuit_state;
    editor.walkthrough_steps.clear();
    editor.walkthrough_preview = Default::default();
    let Some(bytes) = state.ui_state.active_walkthrough_budget_bytes() else {
        return;
    };
    let circuit = &editor.circuit;
    let depth = budget_walkthrough::preview_steps(circuit);
    let summary = &mut editor.walkthrough_preview;
    summary.complete = true;
    let mut remaining = budget_walkthrough::PREVIEW_FOLDED_SCANS;
    for step in 1..=depth {
        let Ok(Some(preview)) =
            budget_walkthrough::preview_availability(circuit, step, bytes, &mut remaining)
        else {
            // Leave this prefix and its successors pending until a step is selected.
            summary.complete = false;
            break;
        };
        summary.steps = step;
        summary.complete &= preview.complete;
        summary.peak_bytes = summary.peak_bytes.max(preview.peak_bytes);
        if let Some((availability, required_bytes)) = preview.marker {
            editor.walkthrough_steps.insert(step, StepMarker { availability, required_bytes });
        }
        if let Some(tail) = preview.blocked_tail {
            summary.steps = tail.visit(circuit, step, |column, availability| {
                editor.walkthrough_steps.insert(
                    column,
                    StepMarker {
                        availability,
                        required_bytes: None,
                    },
                );
            });
            break;
        }
    }
    summary.complete &= summary.steps == circuit.steps.len();
    // Keep the actual selected-prefix result for schedules outside the preview.
    if let Some(walk) = &state.simulation_state.walkthrough {
        update_step_marker(
            &mut editor.walkthrough_steps,
            state.ui_state.current_timestep,
            walk,
        );
    }
}

pub(super) fn update_step_marker(
    marks: &mut std::collections::BTreeMap<usize, StepMarker>,
    step: usize,
    readout: &crate::state::simulation_state::WalkthroughReadout,
) {
    use crate::state::simulation_state::StepAvailability;
    let unknown = readout.wire_one.iter().filter(|p| p.is_none()).count();
    if unknown == 0 {
        marks.remove(&step);
    } else {
        marks.insert(
            step,
            StepMarker {
                availability: if unknown == readout.wire_one.len() {
                    StepAvailability::Unavailable
                } else {
                    StepAvailability::Partial
                },
                required_bytes: readout.required_bytes,
            },
        );
    }
}

pub(super) fn invalidate_edited_gate(state: &mut AppState, column: usize) {
    state.circuit_state.refresh_fold_labels(column + 1);
    if column < state.ui_state.current_timestep {
        state.simulation_state = Default::default();
        if state.ui_state.experiment.is_some() {
            let step = state.ui_state.current_timestep;
            read_step_in_place(state, step);
        }
    }
}

pub(super) fn read_step_in_place(state: &mut AppState, step: usize) {
    let was_open = state.ui_state.show_results_window;
    handle_simulation_message(state, Message::SelectTimestep(step), &mut []);
    state.ui_state.show_results_window = was_open;
}

pub fn handle_simulation_message(
    state: &mut AppState,
    message: Message,
    _messages: &mut [Message],
) {
    let timestep = match message {
        Message::RunSimulation => None,
        Message::SelectTimestep(timestep) => Some(timestep),
        Message::InspectLayoutSite { wire, step } => {
            let circuit = &state.circuit_state.circuit;
            if wire >= circuit.num_qubits || step > circuit.steps.len() {
                return;
            }
            state.ui_state.selected_layout_wire = Some(wire);
            if step == state.ui_state.current_timestep && state.simulation_state.has_readout() {
                state.ui_state.show_results_window = true;
                return;
            }
            Some(step)
        }
        Message::SimulationResultsPageChanged(page_number) => {
            state.simulation_state.pagination.set_page(page_number);
            state.simulation_state.page_input_text =
                state.simulation_state.pagination.current_page.to_string();
            return;
        }
        _ => return,
    };

    state.ui_state.show_results_window = true;
    let circuit = &state.circuit_state.circuit;
    let step_count = timestep
        .unwrap_or(circuit.steps.len())
        .min(circuit.steps.len());
    if timestep.is_some()
        && step_count == state.ui_state.current_timestep
        && state.simulation_state.compact_samples.is_some()
    {
        state.ui_state.error_message = None;
        return;
    }
    state.ui_state.current_timestep = step_count;
    let budget = state.ui_state.active_walkthrough_budget_bytes();
    let indexed_phase = budget.is_none() && state.indexed_phase_workspace(step_count).is_some();
    let (circuit, block) = state
        .circuit_state
        .circuit_and_block(step_count.checked_sub(1));
    let result = if let Some(bytes) = budget {
        budget_walkthrough::run(circuit, step_count, bytes, block).map(
            |(readout, pairs)| {
                state.simulation_state = SimulationState::from_walkthrough(readout);
                pairs
            },
        )
    } else {
        simulate(
            circuit,
            step_count,
            &mut state.simulation_state,
            timestep.is_none(),
            indexed_phase,
            state
                .ui_state
                .grouped_buffer_limit_mib
                .map(|mib| mib.saturating_mul(1 << 20)),
        )
        .map(|()| {
            let block = block?;
            if state.simulation_state.has_phase_index() {
                // All assignments of the disjoint count and work registers are equiprobable.
                let bits = block.count_wires.len() + block.work_wires.len();
                return Some(vec![0.5_f64.powi(bits as i32); block.remainders.len()]);
            }
            Some(modular_pairs(
                state.simulation_state.quantum_state.as_ref()?,
                block,
            ))
        })
    };
    match result {
        Ok(pair_probabilities) => {
            state.simulation_state.modular =
                block.map(|_| crate::state::simulation_state::ModularReadout {
                    step: step_count,
                    pair_probabilities,
                });
            state.simulation_state.ancilla_register =
                crate::components::results_panel::ancilla_register(
                    circuit,
                    &state.simulation_state,
                );
            if let Some(walk) = &state.simulation_state.walkthrough {
                update_step_marker(&mut state.circuit_state.walkthrough_steps, step_count, walk);
            }
            state.ui_state.error_message = None;
            if timestep.is_none() {
                state.circuit_state.circuit.refresh_automatic_sections();
            }
        }
        Err(error) => {
            state.simulation_state = Default::default();
            state.ui_state.error_message = Some(format!("Simulation failed: {error}"));
        }
    }
}

/// Marginalize all spectator wires in the evolved state.
fn modular_pairs(state: &QuantumState, block: &quantsim_core::circuits::ModularBlock) -> Vec<f64> {
    let register = |address: usize, wires: &[usize]| {
        wires
            .iter()
            .enumerate()
            .fold(0, |bits, (i, &wire)| bits | (((address >> wire) & 1) << i))
    };
    let mut pairs = vec![0.; block.remainders.len()];
    for (address, amplitude) in state.state_vector.iter().enumerate() {
        let mass = amplitude.norm_sqr();
        if mass == 0. {
            continue;
        }
        let count = register(address, &block.count_wires);
        if register(address, &block.work_wires) == block.remainders[count] {
            pairs[count] += f64::from(mass);
        }
    }
    pairs
}

fn simulate(
    circuit: &Circuit,
    step_count: usize,
    readout: &mut SimulationState,
    reset_page: bool,
    indexed_phase: bool,
    grouped_bytes: Option<u64>,
) -> Result<(), String> {
    for (column, operations) in circuit.steps.iter().take(step_count).enumerate() {
        if let Some((gate, evolution)) = operations
            .iter()
            .enumerate()
            .find_map(|(i, op)| op.evolution.as_deref().map(|evolution| (i, evolution)))
        {
            return Err(format!(
                "Step {}, gate {}: {} still contains unexpanded molecular evolution. Select its block and choose Expand next gates to run a longer prefix.",
                column + 1, gate + 1, evolution.descriptor
            ));
        }
    }
    if circuit.num_qubits > CircuitState::MAX_DENSE_QUBITS {
        readout.replace_compact_readout(compact_readout(circuit, step_count, grouped_bytes)?);
        return Ok(());
    }
    if indexed_phase {
        let (index, end) = quantsim_core::circuit::PhaseIndex::prefix(circuit, step_count)
            .expect("a complete phase index was planned for this prefix");
        debug_assert_eq!(end, step_count);
        readout.set_phase_readout(index, circuit.num_qubits, reset_page);
        return Ok(());
    }
    #[cfg(not(target_arch = "wasm32"))]
    if prefer_grouped_editor_prefix(circuit, step_count) {
        match grouped_editor_state(circuit, step_count, grouped_bytes) {
            Ok(state) => {
                let probabilities = state.probabilities();
                readout.set_readout(state, &probabilities, reset_page);
                return Ok(());
            }
            // Preserve the default dense retry. When the user has set a
            // grouped limit, show the failure before attempting another allocation.
            Err(error) if grouped_bytes.is_some() => return Err(error),
            Err(_) => {}
        }
    }
    let result = circuit.run_readout_prefix(step_count);
    if let Some(error) = result.diagnostics.into_iter().next() {
        return Err(error.message);
    }

    let state_vector = result
        .final_state_vector
        .ok_or("No state vector was produced.")?;
    let state = QuantumState::from_evolved_vector(circuit.num_qubits, state_vector)?;
    // A fully indexed prefix has uniform magnitude. At editor widths every
    // address exceeds the display threshold, so the exact list size is known.
    let outcomes = state.state_vector.len();
    if readout.populated_indices.capacity() < outcomes
        && quantsim_core::circuit::PhaseIndex::full_workspace_bytes(circuit, step_count).is_some()
    {
        readout.populated_indices.reserve_exact(outcomes - readout.populated_indices.len());
    }
    readout.set_readout(state, &result.final_probabilities, reset_page);
    Ok(())
}

#[cfg(not(target_arch = "wasm32"))]
fn grouped_editor_state(
    circuit: &Circuit,
    step_count: usize,
    grouped_bytes: Option<u64>,
) -> Result<QuantumState, String> {
    use rayon::prelude::*;

    let grouped = circuit
        .run_grouped_prefix_with_budget(step_count, grouped_bytes)
        .map_err(|error| authored_gate_error(circuit, error))?;
    let indices = 0..1usize << circuit.num_qubits;
    let amplitude = |index: usize| {
        let z = grouped.amplitude(index as u128)?;
        Some(nalgebra::Complex::new(z.re as f32, z.im as f32))
    };
    // Each basis address has its own factor product. Indexed collection keeps
    // basis order, and each product retains its original multiplication order.
    let amplitudes = if rayon::current_num_threads() == 1 {
        indices
            .map(amplitude)
            .collect::<Option<Vec<_>>>()
            .ok_or("Grouped amplitude index outside register")?
    } else {
        indices
            .into_par_iter()
            .with_min_len(4096)
            .map(|index| amplitude(index).expect("basis index within register"))
            .collect()
    };
    QuantumState::from_evolved_vector(circuit.num_qubits, amplitudes).map_err(str::to_owned)
}

// Calibrated on native 20- and 21-wire rotation/CX circuits with full editor readout.
#[cfg(not(target_arch = "wasm32"))]
fn prefer_grouped_editor_prefix(circuit: &Circuit, step_count: usize) -> bool {
    use quantsim_core::types::Gate;
    let n = circuit.num_qubits;
    if !(20..=21).contains(&n) || circuit.initial_state.is_some() {
        return false;
    }
    // One mask per wire. Merging on contact bounds the true factor size from above.
    let mut groups: [u32; 21] = std::array::from_fn(|q| 1u32 << q);
    let mut grouped_entries = 0u64;
    let mut gates = 0u64;
    for op in circuit.steps.iter().take(step_count).flatten() {
        if op.matrix.is_some() || op.qubits.iter().any(|&q| q as usize >= n) {
            return false;
        }
        let group = match (&op.id, op.qubits.as_slice()) {
            (Gate::Rx | Gate::Ry, &[q]) if op.params.len() == 1 => groups[q as usize],
            (Gate::CX, &[a, b]) if a != b && op.params.is_empty() => {
                let merged = groups[a as usize] | groups[b as usize];
                for group in &mut groups[..n] {
                    if *group & merged != 0 {
                        *group = merged;
                    }
                }
                merged
            }
            _ => return false,
        };
        grouped_entries += 1u64 << group.count_ones();
        gates += 1;
    }
    // Allow enough gates to amortize expansion into the full editor state.
    gates >= n as u64 && grouped_entries * 16 < (gates << n)
}

fn authored_gate_error(circuit: &Circuit, error: ValidationError) -> String {
    // Input diagnostics share (0, 0) with the first authored gate.
    if error.step == 0 && error.op_index == 0 && circuit.validate_stabilizer_prefix(0).is_err() {
        return error.message;
    }
    format!(
        "Step {}, gate {}: {}",
        error.step + 1,
        error.op_index + 1,
        error.message
    )
}

fn compact_readout(
    circuit: &Circuit,
    step_count: usize,
    grouped_bytes: Option<u64>,
) -> Result<SimulationState, String> {
    use crate::state::wide_readout::{wide_readout_plan, WideReadoutPlan};
    use quantsim_core::core::compact::CompactState;
    let wires = circuit.num_qubits;
    let (method, state) = match wide_readout_plan(circuit, step_count, None) {
        Ok(WideReadoutPlan::Monomial(plan)) => return Ok(SimulationState::from_monomial(plan)),
        Ok(WideReadoutPlan::Compact(plan)) => {
            let method = plan.method();
            plan.execute_with_budget(grouped_bytes).map(|state| (method, state))
        }
        // The core run translates structural failures to their earliest authored gate.
        Err(_) => circuit.run_compact_prefix_with_budget(step_count, grouped_bytes),
    }
    .map_err(|error| authored_gate_error(circuit, error))?;
    let mut readout = match state {
        CompactState::Stabilizer(s) => SimulationState::from_stabilizer(s, wires),
        CompactState::CliffordDiagonal(s) => SimulationState::from_clifford_diagonal(s, wires),
        CompactState::Product(s) => SimulationState::from_product(s, wires),
        CompactState::PairedSite(s) => SimulationState::from_paired_site(s, wires),
        CompactState::Grouped(s) => SimulationState::from_grouped(s, wires),
    };
    readout.planned_method = Some(method);
    Ok(readout)
}

#[cfg(test)]
mod grouped_tests;
#[cfg(test)]
mod period_walkthrough_tests;

#[cfg(test)]
mod tests {
    use crate::state::simulation_state::{COMPACT_SHOTS, MAX_SAMPLE_ROWS};
    use crate::{app::QCSimApp, messages::Message};
    use quantsim_core::{circuit::QubitRole, core::types::Gate, BasisIndex};
    use serde_json::json;

    #[test]
    fn grouped_limit_applies_to_run_and_repeated_prefix_selections() {
        let mut app = QCSimApp::default();
        let steps = json!([
            [{"id":"H", "qubits":[0]}],
            [{"id":"CX", "qubits":[0,21]}],
            [{"id":"ZPow", "qubits":[0], "params":[0.25]}],
            [{"id":"H", "qubits":[0]}],
            [{"id":"CX", "qubits":[0,21]}]
        ]);
        app.handle_message(Message::UpdateCircuitFromJson(
            json!({"num_qubits":22,"steps":steps}).to_string(),
        ));
        app.handle_message(Message::RunSimulation);
        assert!(app.state.ui_state.error_message.is_none());
        let probabilities = app.state.simulation_state.wire_one_probabilities.clone();
        assert_eq!(probabilities.len(), 22);
        app.handle_message(Message::SetGroupedBufferLimit(Some(0)));
        for message in [Message::SelectTimestep(5), Message::RunSimulation] {
            app.handle_message(message);
            let error = app.state.ui_state.error_message.as_deref().unwrap();
            assert!(error.contains("Step 2, gate 1"), "{error}");
            assert!(error.contains("bytes"), "{error}");
            assert!(!app.state.simulation_state.has_readout());
        }
        // The earlier Clifford prefix needs no grouped factor buffers.
        app.handle_message(Message::SelectTimestep(2));
        assert!(app.state.ui_state.error_message.is_none());
        app.handle_message(Message::SetGroupedBufferLimit(Some(1)));
        app.handle_message(Message::RunSimulation);
        assert!(app.state.ui_state.error_message.is_none());
        assert_eq!(
            app.state.simulation_state.wire_one_probabilities,
            probabilities
        );
        app.handle_message(Message::NewCircuit);
        assert_eq!(app.state.ui_state.grouped_buffer_limit_mib, Some(1));
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn native_grouped_export_reports_the_limit_instead_of_retrying_dense() {
        let mut app = QCSimApp::default();
        let prep: Vec<_> = (0..20)
            .map(|q| json!({"id":"Ry", "qubits":[q], "params":[0.4]}))
            .collect();
        let steps = json!([prep, [
            {"id":"Rx", "qubits":[1], "params":[0.3]},
            {"id":"CX", "qubits":[0,19]}
        ]]);
        app.handle_message(Message::UpdateCircuitFromJson(
            json!({"num_qubits":20,"steps":steps}).to_string(),
        ));
        assert!(super::prefer_grouped_editor_prefix(
            &app.state.circuit_state.circuit,
            2
        ));
        app.handle_message(Message::SetGroupedBufferLimit(Some(0)));
        app.handle_message(Message::RunSimulation);
        let error = app.state.ui_state.error_message.as_deref().unwrap();
        assert!(error.contains("Step 2, gate 2"), "{error}");
        assert!(error.contains("bytes"), "{error}");
        assert!(!app.state.simulation_state.has_readout());
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn grouped_editor_export_preserves_amplitude_bits_across_worker_counts() {
        use quantsim_core::{circuit::Circuit, types::Operation};

        let mut circuit = Circuit::new(15);
        circuit.steps = vec![
            vec![Operation::new(Gate::Ry, vec![14], vec![0.7])],
            vec![Operation::new(Gate::CX, vec![14, 1], vec![])],
            vec![Operation::new(Gate::Rx, vec![12], vec![-0.4])],
            vec![Operation::new(Gate::Ry, vec![1], vec![0.3])],
        ];
        let depth = circuit.steps.len();
        let grouped = circuit.run_grouped_prefix(depth).unwrap();
        for workers in [1, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            let state =
                pool.install(|| super::grouped_editor_state(&circuit, depth, None).unwrap());
            assert_eq!(state.state_vector.len(), 1 << 15);
            for (i, actual) in state.state_vector.iter().enumerate() {
                let expected = grouped.amplitude(i as u128).unwrap();
                assert_eq!(actual.re.to_bits(), (expected.re as f32).to_bits());
                assert_eq!(actual.im.to_bits(), (expected.im as f32).to_bits());
            }
        }
    }

    #[cfg(not(target_arch = "wasm32"))]
    #[test]
    fn editor_route_depends_on_when_groups_merge() {
        use quantsim_core::{circuit::Circuit, types::Operation};

        let mut circuit = Circuit::new(20);
        let rotations: Vec<_> = (0..20)
            .map(|q| Operation::new(Gate::Ry, vec![q], vec![0.5]))
            .collect();
        circuit.steps = vec![rotations; 8];
        for q in 1..20 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![0, q], vec![])]);
        }
        let depth = circuit.steps.len();
        assert!(super::prefer_grouped_editor_prefix(&circuit, depth));
        // Moving just two of the eight rotation columns after the full merge
        // already makes the optimized dense kernel preferable.
        circuit.steps.rotate_left(2);
        assert!(!super::prefer_grouped_editor_prefix(&circuit, depth));
        circuit.steps.rotate_right(2);
        circuit
            .steps
            .push(vec![Operation::new(Gate::H, vec![0], vec![])]);
        assert!(super::prefer_grouped_editor_prefix(&circuit, depth));
        assert!(!super::prefer_grouped_editor_prefix(&circuit, depth + 1));
    }

    #[test]
    fn automatic_paired_site_readout_tracks_bell_pairs() {
        use quantsim_core::{circuit::Circuit, types::Operation};
        let mut circuit = Circuit::new(24);
        for i in 0..12 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::H, vec![i], vec![])]);
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![i, i + 12], vec![])]);
        }
        for i in 0..11 {
            circuit.steps.push(vec![Operation::new(
                Gate::CZPow,
                vec![i, i + 1],
                vec![0.25],
            )]);
        }
        let mut readout = crate::state::SimulationState::default();
        super::simulate(
            &circuit,
            circuit.steps.len(),
            &mut readout,
            true,
            false,
            None,
        )
        .unwrap();
        assert_eq!(readout.retained_paired_site_bytes(), Some(2816));
        assert_eq!(readout.wire_one_probabilities, vec![0.5; 24]);
        for (bits, _) in &readout.compact_samples.as_ref().unwrap().rows {
            let bits = u32::try_from(bits).unwrap();
            assert_eq!(bits >> 12, bits & 4095);
        }
    }

    #[test]
    fn wide_ghz_samples_only_correlated_outcomes_at_the_selected_step() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("ghz_50.json".to_owned()));
        assert!(app.state.ui_state.error_message.is_none());
        for (step, entangled_wires) in [(6, 32), (7, 50)] {
            app.handle_message(Message::SelectTimestep(step));
            assert!(app.state.ui_state.error_message.is_none());
            let readout = &app.state.simulation_state;
            let samples = readout.compact_samples.as_ref().unwrap();
            assert_eq!(samples.distinct, 2);
            let ones = BasisIndex::from((1_u128 << entangled_wires) - 1);
            assert!(samples
                .rows
                .iter()
                .any(|(bits, _)| *bits == BasisIndex::ZERO));
            assert!(samples.rows.iter().any(|(bits, _)| *bits == ones));
            assert_eq!(samples.rows.iter().map(|r| r.1).sum::<u32>(), COMPACT_SHOTS);
            assert!(readout.quantum_state.is_none());
            assert!(readout.populated_indices.is_empty());
            assert_eq!(readout.wire_one_probabilities.len(), 50);
            assert!(readout.wire_one_probabilities[..entangled_wires]
                .iter()
                .all(|&p| p == 0.5));
            assert!(readout.wire_one_probabilities[entangled_wires..]
                .iter()
                .all(|&p| p == 0.0));
        }
    }

    #[test]
    fn ghz_at_256_wires_keeps_high_bits_in_samples_and_waveform() {
        let wires = 256;
        let mut steps = vec![vec![json!({"id":"H","qubits":[0]})]];
        for wire in 1..wires {
            steps.push(vec![json!({"id":"CX","qubits":[wire - 1, wire]})]);
        }

        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(
            json!({"num_qubits":wires,"steps":steps}).to_string(),
        ));
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        let readout = &mut app.state.simulation_state;
        assert_eq!(readout.wire_one_probabilities, vec![0.5; wires]);
        let samples = readout.compact_samples.as_ref().unwrap();
        let ones = (BasisIndex::from(1u8) << wires) - 1u8;
        assert_eq!(samples.distinct, 2);
        assert!(samples
            .rows
            .iter()
            .any(|(bits, _)| *bits == BasisIndex::ZERO));
        assert!(samples.rows.iter().any(|(bits, _)| *bits == ones));
        assert_eq!(samples.rows.iter().map(|r| r.1).sum::<u32>(), COMPACT_SHOTS);

        readout.set_waveform_window(BasisIndex::ZERO, ones.clone());
        let wave = readout.waveform().unwrap();
        assert_eq!(wave.last_index, ones);
        assert_eq!(wave.points.len(), 2);
        for amp in &wave.points {
            assert!((amp.re - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12);
            assert_eq!(amp.im, 0.0);
        }
    }

    #[test]
    fn a_clifford_prefix_reports_a_subsequent_explicit_matrix() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(
            json!({"num_qubits":50,"steps":[[{"id":"H","qubits":[0]}],[{"id":"CX","qubits":[0,49]}],[]]}).to_string(),
        ));
        app.handle_message(Message::PlaceGate(Gate::Custom, 0, 2));
        app.handle_message(Message::RunSimulation);
        let error = app.state.ui_state.error_message.as_ref().unwrap();
        assert!(error.contains("Step 3, gate 1"), "{error}");
        assert!(error.contains("explicit matrix"), "{error}");
    }

    #[test]
    fn nine_wire_group_preserves_readable_prefixes_and_bounded_rows() {
        let independent: Vec<_> = (0..50).map(|q| json!({"id":"H","qubits":[q]})).collect();
        let mut columns = vec![independent];
        for wire in 1..9 {
            columns.push(vec![json!({"id":"CZPow","qubits":[0,wire],"params":[0.3]})]);
        }
        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(
            json!({"num_qubits":50,"steps":columns}).to_string(),
        ));
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        assert_eq!(app.state.simulation_state.group_wires(0).unwrap().len(), 9);

        app.handle_message(Message::SelectTimestep(8));
        assert_eq!(app.state.ui_state.error_message, None);
        let readout = &app.state.simulation_state;
        assert_eq!(readout.group_wires(0).unwrap().len(), 8);
        assert!(readout
            .wire_one_probabilities
            .iter()
            .all(|&p| (p - 0.5).abs() < 1e-6));
        let samples = readout.compact_samples.as_ref().unwrap();
        assert!(samples.distinct > MAX_SAMPLE_ROWS && samples.distinct <= COMPACT_SHOTS as usize);
        assert_eq!(samples.rows.len(), MAX_SAMPLE_ROWS);
        assert!(samples.rows.is_sorted_by(
            |(a, count_a), (b, count_b)| count_a > count_b || (count_a == count_b && a <= b)
        ));
        assert!(samples.rows.iter().map(|r| r.1).sum::<u32>() < COMPACT_SHOTS);

        app.handle_message(Message::DeleteGate(0, 0));
        assert!(!app.state.simulation_state.has_readout());
    }

    #[test]
    fn wide_fourier_template_prepares_a_delta_then_shows_two_periods() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("qft_50.json".into()));
        for (step, input) in [(0, 0), (1, 1u128 << 45)] {
            app.handle_message(Message::SelectTimestep(step));
            assert_eq!(app.state.ui_state.error_message, None);
            let readout = &app.state.simulation_state;
            assert_eq!(
                readout.compact_samples.as_ref().unwrap().rows,
                [(BasisIndex::from(input), COMPACT_SHOTS)]
            );
            let wave = readout.waveform().unwrap();
            assert_eq!((&wave.first, &wave.stride), (&input.into(), &1u8.into()));
            assert_eq!(wave.points[0], nalgebra::Complex::ONE);
            assert!(wave.points[1..]
                .iter()
                .all(|&z| z == nalgebra::Complex::ZERO));
        }
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        assert_eq!(app.state.ui_state.current_timestep, 101);
        let wave = app.state.simulation_state.waveform().unwrap();
        assert_eq!(
            (&wave.first, &wave.stride, wave.points.len()),
            (&BasisIndex::ZERO, &1u8.into(), 64)
        );
        let amplitude = 2.0_f64.powi(-25);
        for (index, point) in wave.points.iter().enumerate() {
            let angle = std::f64::consts::TAU * index as f64 / 32.0;
            let expected = nalgebra::Complex::from_polar(amplitude, angle);
            assert!(
                (*point - expected).norm() < amplitude * 1e-6,
                "index {index}"
            );
        }
    }

    #[test]
    fn wide_fourier_phase_edit_flows_into_an_entangling_gate() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("qft_50.json".into()));
        let end = app.state.circuit_state.num_timesteps;
        app.handle_message(Message::ChangeTimesteps(end + 2));
        app.handle_message(Message::PlaceGate(Gate::H, 0, end));
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        let readout = &app.state.simulation_state;
        let expected = (std::f64::consts::PI / 32.0).sin().powi(2);
        assert!((readout.wire_one_probabilities[0] - expected).abs() < 1e-6);

        app.handle_message(Message::SelectGateForEditing(45, 5));
        app.handle_message(Message::UpdateGateAngle(1.0 / 3.0));
        assert!(!app.state.simulation_state.has_readout());
        app.handle_message(Message::SelectTimestep(end + 2));
        assert_eq!(app.state.ui_state.error_message, None);
        let readout = &app.state.simulation_state;
        assert!((readout.wire_one_probabilities[0] - 0.25).abs() < 1e-6);
        assert!(readout.wire_one_probabilities[1..]
            .iter()
            .all(|&p| (p - 0.5).abs() < 1e-6));
        assert!(readout.quantum_state.is_none() && readout.populated_indices.is_empty());
        let samples = readout.compact_samples.as_ref().unwrap();
        assert_eq!(samples.rows.len(), MAX_SAMPLE_ROWS);
        assert!(samples.distinct > MAX_SAMPLE_ROWS && samples.distinct <= COMPACT_SHOTS as usize);

        app.handle_message(Message::PlaceMultiQubitGate(Gate::CX, vec![49, 0], end + 1));
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        assert!((app.state.simulation_state.wire_one_probabilities[0] - 0.5).abs() < 1e-6);
        app.handle_message(Message::SelectTimestep(end + 1));
        assert_eq!(app.state.ui_state.error_message, None);
        assert!((app.state.simulation_state.wire_one_probabilities[0] - 0.25).abs() < 1e-6);
    }

    #[test]
    fn run_and_stepping_show_interference_after_a_terminal_basis_change() {
        // The last wire starts in |+>. CZ makes its relative sign depend on
        // the fanout bit. T and H turn that sign into a conditional bias.
        let mut steps = vec![vec![
            json!({"id":"H","qubits":[0]}),
            json!({"id":"H","qubits":[21]}),
        ]];
        for wire in 1..16 {
            steps.push(vec![json!({"id":"CX","qubits":[0,wire]})]);
        }
        steps.push(vec![json!({"id":"CZ","qubits":[0,21]})]);
        steps.push(vec![json!({"id":"ZPow","qubits":[21],"params":[0.25]})]);
        let diagonal = steps.len();
        steps.push(vec![json!({"id":"H","qubits":[21]})]);
        steps.push(vec![json!({"id":"SqrtZ","qubits":[21]})]);
        steps.push(vec![json!({"id":"Rx","qubits":[21],"params":[0.5]})]);
        steps.push(vec![json!({"id":"CX","qubits":[0,21]})]);

        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(
            json!({"num_qubits":22,"steps":steps}).to_string(),
        ));
        app.handle_message(Message::RunSimulation);
        assert_eq!(app.state.ui_state.error_message, None);
        let k = std::f64::consts::FRAC_1_SQRT_2;
        let expected_target_probability = (1.0 - 0.5_f64.cos() * k) / 2.0;
        assert!(
            (app.state.simulation_state.wire_one_probabilities[21] - expected_target_probability)
                .abs()
                < 1e-6
        );

        app.handle_message(Message::SelectTimestep(diagonal + 1));
        assert_eq!(app.state.ui_state.error_message, None);
        let readout = &app.state.simulation_state;
        assert_eq!(
            readout.solver_label(),
            Some("Clifford prefix with a final one-wire basis change")
        );
        assert!((readout.wire_one_probabilities[21] - 0.5).abs() < 1e-6);
        let samples = readout.compact_samples.as_ref().unwrap();
        let low = (1u32 << 16) - 1;
        let high = 1u32 << 21;
        for address in [0, low, high, high | low] {
            assert!(samples
                .rows
                .iter()
                .any(|(bits, _)| bits == &BasisIndex::from(address)));
        }
        assert_eq!(samples.distinct, 4);

        app.handle_message(Message::SelectTimestep(diagonal + 3));
        let readout = &mut app.state.simulation_state;
        assert_eq!(
            readout.solver_label(),
            Some("Clifford prefix with a final one-wire basis change")
        );
        readout.set_waveform_window(BasisIndex::ZERO, BasisIndex::from(high));
        let points = &readout.waveform().unwrap().points;
        let t = nalgebra::Complex::new(k, k);
        let h0 = (1.0 + t) * (0.5 * k);
        let h1 = (1.0 - t) * (0.5 * k);
        let (sin, cos) = 0.25_f64.sin_cos();
        let a0 = h0 * cos + h1 * sin;
        let a1 = nalgebra::Complex::<f64>::i() * (h1 * cos - h0 * sin);
        assert!((points[0].re - a0.norm()).abs() < 1e-6);
        assert!((points[1] - a1 * a0.conj() / a0.norm()).norm() < 1e-6);
        app.handle_message(Message::SelectTimestep(diagonal));
        assert_eq!(
            app.state.simulation_state.solver_label(),
            Some("Clifford prefix with diagonal phases")
        );
    }

    #[test]
    fn selected_prefix_reports_every_wire_and_high_index_joint_states() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::ChangeQubits(5));
        for wire in [3, 4] {
            app.handle_message(Message::PlaceGate(Gate::X, wire, 0));
        }
        app.handle_message(Message::PlaceGate(Gate::H, 1, 0));
        app.handle_message(Message::PlaceGate(Gate::Z, 1, 1));
        app.handle_message(Message::SelectTimestep(2));

        assert!(app.state.ui_state.show_results_window);
        let readout = &app.state.simulation_state;
        assert_eq!(readout.populated_indices, [24, 26]);
        for (actual, expected) in readout
            .wire_one_probabilities
            .iter()
            .zip([0.0, 0.5, 0.0, 1.0, 1.0])
        {
            assert!((actual - expected).abs() < 1e-6);
        }
        assert_eq!(readout.wire_one_probabilities.len(), 5);
        let amplitudes = &readout.quantum_state.as_ref().unwrap().state_vector;
        assert!(amplitudes[24].re > 0.7 && amplitudes[26].re < -0.7);

        app.handle_message(Message::SelectTimestep(0));
        assert_eq!(app.state.simulation_state.populated_indices, [0]);
        assert_eq!(app.state.simulation_state.wire_one_probabilities, [0.0; 5]);
    }

    #[test]
    fn readout_stays_valid_until_the_selected_prefix_or_input_changes() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::SelectTimestep(1));
        app.handle_message(Message::SetQubitRole {
            row: 0,
            role: Some(QubitRole::Data),
        });
        app.handle_message(Message::PlaceGate(Gate::X, 0, 1));
        assert_eq!(app.state.simulation_state.populated_indices, [0]);

        app.handle_message(Message::MoveGate(0, 1, 0, 0));
        assert!(app.state.simulation_state.quantum_state.is_none());
        assert_eq!(app.state.ui_state.current_timestep, 1);
        app.handle_message(Message::SelectTimestep(1));
        assert_eq!(app.state.simulation_state.populated_indices, [1]);

        app.handle_message(Message::PlaceGate(Gate::X, 0, 0)); // Occupied.
        assert!(app.state.simulation_state.quantum_state.is_some());
        app.handle_message(Message::DeleteGate(0, 0));
        assert!(app.state.simulation_state.quantum_state.is_none());

        app.handle_message(Message::SelectTimestep(0));
        let mut input = vec![nalgebra::Complex::new(0.0, 0.0); 4];
        input[2].im = 1.0;
        app.handle_message(Message::ApplyInitialStateFromEditor(input));
        assert!(app.state.simulation_state.quantum_state.is_none());
        app.handle_message(Message::SelectTimestep(0));
        assert_eq!(
            app.state.simulation_state.wire_one_probabilities,
            [0.0, 1.0]
        );
        app.handle_message(Message::ResetInitialState);
        assert!(app.state.simulation_state.quantum_state.is_none());
    }
}
