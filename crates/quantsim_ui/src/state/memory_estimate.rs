use super::simulation_state::{
    COMPACT_SHOTS, MAX_PROBABILITY_BINS, MAX_SAMPLE_ROWS, WAVEFORM_POINTS,
};
use super::wide_readout::{wide_readout_plan, WideReadoutPlan};
use super::{AppState, CircuitState};
use nalgebra::Complex;
use quantsim_core::circuit::{Circuit, PhaseIndex};
use quantsim_core::core::compact::CompactMethod;
use quantsim_core::stabilizer::StabilizerState;
use quantsim_core::types::{GateMatrix, Operation};
use quantsim_core::BasisIndex;
use std::mem::size_of;

const AMPLITUDE: u128 = size_of::<Complex<f32>>() as u128;
const INDEX: u128 = size_of::<usize>() as u128;
const COMPLEX64: u128 = size_of::<Complex<f64>>() as u128;
const SATURATED: u128 = u64::MAX as u128;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct WideBufferEstimate {
    bytes: u128,
    pub(crate) replay_factor_limit_mib: Option<u64>,
}

/// A conservative allowance for the major buffers of a full UI Run.
/// Work in wide byte counts on wasm32 too. `Some(u64::MAX)` also represents
/// estimates beyond the displayable byte count. `None` means unknown.
pub(crate) fn estimated_peak_bytes(state: &AppState) -> Option<u64> {
    estimate(state, None)
}

pub(crate) fn displayed_peak_bytes(state: &mut AppState) -> Option<u64> {
    let editor = &mut state.circuit_state;
    if editor.circuit.num_qubits > CircuitState::MAX_DENSE_QUBITS {
        editor
            .wide_buffer_estimate
            .get_or_insert_with(|| wide_run_bytes(&editor.circuit));
    }
    estimate(state, state.circuit_state.wide_buffer_estimate)
}

fn estimate(state: &AppState, cached_wide_buffers: Option<WideBufferEstimate>) -> Option<u64> {
    let circuit = &state.circuit_state.circuit;
    let readout = &state.simulation_state;
    if circuit.num_qubits == 0 {
        return None;
    }

    // Include retained buffers that overlap the next run.
    let mut bytes = readout.populated_indices.capacity() as u128 * INDEX;
    let overview_bytes = size_of::<[f64; MAX_PROBABILITY_BINS]>() as u128;
    bytes += readout.retained_phase_index_bytes() as u128;
    bytes += overview_bytes; // The existing Results panel retains one overview.
    let wave_point = size_of::<Complex<f64>>() as u128;
    bytes += WAVEFORM_POINTS as u128 * wave_point;
    if let Some(wave) = readout.waveform() {
        bytes += wave.points.capacity() as u128 * wave_point;
    }
    if let Some(samples) = &readout.compact_samples {
        let wires = readout.wire_one_probabilities.len();
        bytes += samples.rows.capacity() as u128
            * (size_of::<(BasisIndex, u32)>() as u128 + digits(wires));
        // The previous state still exists while the next run is being built, including
        // after a gate edit. Use its stored factors rather than the new circuit's links.
        bytes += if let Some(amplitudes) = readout.retained_group_amplitudes() {
            amplitudes as u128 * COMPLEX64 + wires as u128 * 128
        } else if let Some(retained) = readout.retained_monomial_bytes() {
            u128::from(retained)
        } else if let Some(phases) = readout.retained_tableau_phase_bytes() {
            stabilizer_readout_bytes(wires, 1) + phases as u128
        } else {
            readout.retained_paired_site_bytes().unwrap_or(0) as u128 + wires as u128 * 64
        };
    }
    bytes += (circuit.num_qubits as u128 + readout.wire_one_probabilities.capacity() as u128)
        * size_of::<f64>() as u128;
    for previous in readout.quantum_state.iter().chain(&readout.snapshot_states) {
        bytes += previous.state_vector.data.as_vec().capacity() as u128 * AMPLITUDE;
    }
    bytes += state.initial_state_editor_state.state_vector.capacity() as u128 * AMPLITUDE;
    if let Some(input) = &circuit.initial_state {
        bytes += input.capacity() as u128 * AMPLITUDE;
    }

    if circuit.num_qubits > CircuitState::MAX_DENSE_QUBITS {
        // The next compact readout is built before it replaces the current one.
        bytes += cached_wide_buffers
            .unwrap_or_else(|| wide_run_bytes(circuit))
            .bytes
            + overview_bytes;
        return Some(bytes.min(SATURATED) as u64);
    }

    let outcomes = u128::from(1u64.checked_shl(circuit.num_qubits.try_into().ok()?)?);
    if let Some(workspace) = PhaseIndex::full_workspace_bytes(circuit, circuit.steps.len()) {
        bytes += u128::from(workspace);
        if state.prefers_indexed_phase(workspace) {
            // The joint table addresses its rows directly. The waveform and wire
            // probabilities are already counted above.
            bytes += overview_bytes;
        } else {
            // Small registers and experiment readouts may request the full vector.
            bytes += outcomes * (AMPLITUDE + size_of::<f32>() as u128);
            if outcomes > readout.populated_indices.capacity() as u128 {
                bytes += outcomes * INDEX;
            }
        }
        return Some(bytes.min(SATURATED) as u64);
    }
    // Allow for dense kernel scratch as well as the full editor readout on other routes.
    bytes += outcomes * (AMPLITUDE + size_of::<f32>() as u128 + 2 * INDEX);
    if circuit.initial_state.is_none() {
        // A wire preparation can synthesize up to two single-qubit gates.
        bytes += circuit.initial_preps.iter().flatten().count() as u128 * 2 * gate_bytes(2, 4);
    }

    for op in circuit.steps.iter().flatten() {
        let (rows, entries) = match op.matrix.as_deref() {
            Some(GateMatrix::BigEndian(m)) => (m.nrows(), m.data.as_vec().capacity()),
            Some(GateMatrix::LittleEndian(m)) => (m.nrows(), m.nnz()),
            None => {
                let rows = 1usize << circuit.registry.get_meta(&op.id)?.arity.as_usize();
                (rows, rows * rows)
            }
        };
        bytes += gate_bytes(rows as u128, entries as u128);
    }
    Some(bytes.min(SATURATED) as u64)
}

// Two times the packed limb count allows for Vec capacity growth in a BigUint.
fn digits(wires: usize) -> u128 {
    2 * wires.div_ceil(64).max(2) as u128 * 8
}

fn stabilizer_readout_bytes(wires: usize, rows_per_wire: u128) -> u128 {
    let row = 2 * (size_of::<BasisIndex>() as u128 + digits(wires)) + INDEX;
    (wires as u128)
        .saturating_mul(rows_per_wire * row)
        .min(SATURATED)
}

fn wide_run_bytes(circuit: &Circuit) -> WideBufferEstimate {
    let wires = circuit.num_qubits;
    let packed = size_of::<BasisIndex>() as u128 + digits(wires);
    let row = size_of::<(BasisIndex, u32)>() as u128 + digits(wires);
    let shots = u128::from(COMPACT_SHOTS);
    let authored: u128 = circuit
        .steps
        .iter()
        .map(|ops| {
            ops.capacity() as u128 * size_of::<Operation>() as u128
                + ops
                    .iter()
                    .filter_map(|op| op.matrix.as_deref())
                    .map(|m| {
                        let buffers = match m {
                            GateMatrix::BigEndian(m) => {
                                m.data.as_vec().capacity() as u128 * AMPLITUDE
                            }
                            GateMatrix::LittleEndian(m) => {
                                m.nnz() as u128 * (AMPLITUDE + INDEX)
                                    + (m.nrows() as u128 + 1) * INDEX
                            }
                        };
                        size_of::<GateMatrix>() as u128 + buffers
                    })
                    .sum::<u128>()
        })
        .sum();
    let plan = wide_readout_plan(circuit, circuit.steps.len(), None).ok();
    // Product and grouped sampling use inline outcomes through 128 wires. The
    // per-shot counting allowance includes Vec growth and covers the smaller
    // grouped sampling scratch, which is dropped before counting begins.
    let per_shot = if wires <= u128::BITS as usize
        && matches!(&plan, Some(WideReadoutPlan::Compact(p)) if matches!(
            p.method(),
            CompactMethod::Product | CompactMethod::ProductOrGrouped | CompactMethod::Grouped
        )) {
        (size_of::<u128>() + 2 * size_of::<(u128, u32)>()) as u128
    } else {
        packed + 2 * row + 32
    };
    let samples = shots * per_shot + MAX_SAMPLE_ROWS as u128 * row;
    let mut replay_factor_limit_mib = None;
    let evolution = match plan {
        Some(WideReadoutPlan::Monomial(readout)) => u128::from(readout.workspace_bytes()),
        Some(WideReadoutPlan::Compact(plan))
            if matches!(
                plan.method(),
                CompactMethod::Stabilizer | CompactMethod::CliffordDiagonal
            ) =>
        {
            let tableau = StabilizerState::packed_payload_bytes(wires).min(SATURATED)
                + stabilizer_readout_bytes(wires, 2)
                + wires as u128 * (packed + INDEX);
            // Recovering absolute phase through a Clifford prefix can require
            // a temporary amplitude index while the original tableau is live.
            if plan.method() == CompactMethod::CliffordDiagonal {
                2 * tableau + plan.diagonal_phase_bytes() as u128
            } else {
                tableau
            }
        }
        Some(WideReadoutPlan::Compact(plan)) if plan.method() == CompactMethod::PairedSite => {
            let bounds = plan.mps_storage().expect("paired-site layout");
            // Sampling or computing marginals may clone the full tensor chain.
            // Pairing, QR, unpacking and restoring the gauge temporarily hold
            // several matrices of up to (four physical states × bond)² entries.
            let pair_entries = (4 * bounds.max_bond as u128).pow(2);
            let tensors = 2 * u128::from(bounds.tensor_entries);
            let mps = ((tensors + 8 * pair_entries) * COMPLEX64 + wires as u128 * 256)
                .max(u128::from(plan.strip_replay_workspace_bytes().unwrap_or(0)));
            if let Some(limit) = bounds.retry_entries {
                replay_factor_limit_mib = Some((limit as u64 * COMPLEX64 as u64) >> 20);
                mps.max(grouped_bytes(circuit, limit as u128))
            } else {
                mps
            }
        }
        _ => grouped_bytes(circuit, u128::MAX),
    };
    WideBufferEstimate {
        bytes: authored + evolution + samples,
        replay_factor_limit_mib,
    }
}

fn grouped_bytes(circuit: &Circuit, max_entries: u128) -> u128 {
    // A merge or split may hold its inputs and outputs simultaneously.
    (2 * u128::from(quantsim_core::core::grouped::amplitude_bound(circuit))).min(max_entries)
        * COMPLEX64
        + circuit.num_qubits as u128 * 128
        + 8 * 8 * (AMPLITUDE + COMPLEX64)
}

fn gate_bytes(rows: u128, entries: u128) -> u128 {
    // Count the authored, cloned and reordered dense matrices, growing sparse
    // value/index buffers, and the per-row gate workspace together.
    entries * (3 * AMPLITUDE + 2 * (AMPLITUDE + INDEX))
        + (rows + 1) * (2 * AMPLITUDE + 3 * INDEX)
        + 2 * (size_of::<Operation>() + size_of::<GateMatrix>()) as u128
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{messages::Message, QCSimApp};
    use nalgebra::DMatrix;
    use quantsim_core::types::Gate;

    #[test]
    fn counts_imported_input_and_explicit_gate_storage() {
        let mut state = AppState::new();
        let small = estimated_peak_bytes(&state).unwrap();
        assert!(small > 0 && small < 1024 * 1024);

        // Reserve extra space so this also checks retained capacity, not just length.
        let mut input = Vec::with_capacity(16);
        input.resize(4, Complex::default());
        input[0].re = 1.0;
        let input_bytes = input.capacity() as u64 * AMPLITUDE as u64;
        state.circuit_state.circuit.initial_state = Some(input);
        assert_eq!(estimated_peak_bytes(&state), Some(small + input_bytes));

        let mut op = Operation::new(Gate::Custom, vec![0, 1], vec![]);
        op.matrix = Some(Box::new(GateMatrix::BigEndian(DMatrix::identity(4, 4))));
        state.circuit_state.circuit.steps.push(vec![op]);
        assert!(estimated_peak_bytes(&state).unwrap() >= small + input_bytes + 3 * 16 * 8);
    }

    #[test]
    fn estimates_cover_measured_first_run_and_rerun_at_21_qubits() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::UpdateCircuitFromJson(
            r#"{"num_qubits":21,"steps":[[{"id":"H","qubits":[0]}]]}"#.into(),
        ));
        let mib = 1024 * 1024;
        let first = estimated_peak_bytes(&app.state).unwrap();
        assert!((40 * mib..80 * mib).contains(&first));
        app.handle_message(Message::RunSimulation);
        let rerun = estimated_peak_bytes(&app.state).unwrap();
        assert!(rerun >= 56 * mib && rerun >= first + 16 * mib);
    }

    #[test]
    fn full_phase_readout_counts_the_new_and_retained_indexes() {
        let mut app = QCSimApp::default();
        let mut circuit = Circuit::new(20);
        for (gate, params) in [(Gate::H, vec![]), (Gate::ZPow, vec![0.25])] {
            circuit.steps.push(
                (0..20)
                    .map(|q| Operation::new(gate.clone(), vec![q], params.clone()))
                    .collect(),
            );
        }
        for q in 0..19 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![q, q + 1], vec![])]);
        }
        app.handle_message(Message::UpdateCircuitFromJson(
            serde_json::json!({"num_qubits":20, "steps":circuit.steps}).to_string(),
        ));
        let first = displayed_peak_bytes(&mut app.state).unwrap();
        let circuit = &app.state.circuit_state.circuit;
        let workspace = PhaseIndex::full_workspace_bytes(circuit, circuit.steps.len()).unwrap();
        assert!((workspace..workspace + 4 * 1024).contains(&first));

        app.handle_message(Message::RunSimulation);
        let readout = &app.state.simulation_state;
        let retained = readout.retained_phase_index_bytes() as u64;
        assert!(retained > 0 && retained <= workspace);
        assert!(readout.quantum_state.is_none() && readout.populated_indices.capacity() == 0);
        assert_eq!(readout.pagination.total_entries, 1 << 20);
        let rerun = displayed_peak_bytes(&mut app.state).unwrap();
        assert!((first + retained..first + retained + 4 * 1024).contains(&rerun));
        app.handle_message(Message::RunSimulation);
        assert_eq!(displayed_peak_bytes(&mut app.state), Some(rerun));

        let circuit = &app.state.circuit_state.circuit;
        let dense = circuit.run_readout_prefix(circuit.steps.len());
        assert!(dense.diagnostics.is_empty());
        let amplitudes = dense.final_state_vector.unwrap();
        assert_eq!(amplitudes.len(), 1 << 20);
        let readout = &app.state.simulation_state;
        for (index, expected) in amplitudes.iter().enumerate() {
            let actual = readout.basis_amplitude(index).unwrap();
            assert_eq!(
                (actual.re.to_bits(), actual.im.to_bits()),
                (expected.re.to_bits(), expected.im.to_bits()),
                "basis index {index}"
            );
        }
        assert_eq!(readout.basis_amplitude(amplitudes.len()), None);

        app.state
            .circuit_state
            .circuit
            .steps
            .push(vec![Operation::new(Gate::H, vec![3], vec![])]);
        assert_eq!(
            PhaseIndex::full_workspace_bytes(&app.state.circuit_state.circuit, usize::MAX),
            None
        );
        assert!(displayed_peak_bytes(&mut app.state).unwrap() >= (1 << 20) * AMPLITUDE as u64);
    }

    #[test]
    fn compact_estimate_scales_with_wires_and_samples_including_on_wasm32() {
        let mut state = AppState::new();
        for qubits in [22, 50, 64, 65, 128, 129, 256] {
            state.circuit_state.circuit.num_qubits = qubits;
            let peak = estimated_peak_bytes(&state).unwrap();
            assert!((13_192..1024 * 1024).contains(&peak));
        }
        state.circuit_state.circuit.num_qubits = 0;
        assert_eq!(estimated_peak_bytes(&state), None);
        #[cfg(target_pointer_width = "64")]
        {
            state.circuit_state.circuit.num_qubits = usize::MAX;
            assert_eq!(estimated_peak_bytes(&state), Some(u64::MAX));
        }
    }

    #[test]
    fn only_observed_mps_trials_include_the_platform_replay_allowance() {
        let mut circuit = Circuit::new(32);
        circuit
            .initial_preps
            .fill(Some(quantsim_core::types::QubitPrep::Plus));
        for sweep in 1..=8 {
            for q in 1..32 {
                circuit
                    .steps
                    .push(vec![Operation::new(Gate::CRz, vec![q - 1, q], vec![0.125])]);
            }
            if sweep == 1 {
                assert_eq!(wide_run_bytes(&circuit).replay_factor_limit_mib, None);
            }
        }
        let expected = if cfg!(target_arch = "wasm32") {
            256
        } else {
            2048
        };
        assert_eq!(
            wide_run_bytes(&circuit).replay_factor_limit_mib,
            Some(expected)
        );
    }

    #[test]
    fn painted_estimate_refreshes_on_same_size_gate_edits() {
        let mut app = QCSimApp::default();
        let mut circuit = Circuit::new(22);
        circuit
            .steps
            .push(vec![Operation::new(Gate::H, vec![0], vec![])]);
        for q in 1..22 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![0, q], vec![])]);
        }
        let edited_step = circuit.steps.len();
        circuit
            .steps
            .push(vec![Operation::new(Gate::ZPow, vec![21], vec![0.25])]);
        // CZ stays in a diagonal suffix, but couples the mixed wire after Rx.
        circuit
            .steps
            .push(vec![Operation::new(Gate::CZ, vec![0, 21], vec![])]);
        for (gate, small) in [(Gate::ZPow, true), (Gate::Rx, false), (Gate::ZPow, true)] {
            circuit.steps[edited_step][0].id = gate;
            app.handle_message(Message::UpdateCircuitFromJson(
                serde_json::json!({"num_qubits":22, "steps":circuit.steps}).to_string(),
            ));
            assert!(app.state.circuit_state.wide_buffer_estimate.is_none());
            let fresh = app.state.estimated_run_buffer_bytes().unwrap();
            assert_eq!(fresh < 1024 * 1024, small);
            assert_eq!(displayed_peak_bytes(&mut app.state), Some(fresh));
            assert!(app.state.circuit_state.wide_buffer_estimate.is_some());
            assert_eq!(displayed_peak_bytes(&mut app.state), Some(fresh));
        }
        let cached = app.state.circuit_state.wide_buffer_estimate;
        let before_step = displayed_peak_bytes(&mut app.state).unwrap();
        app.handle_message(Message::SelectTimestep(1));
        assert_eq!(app.state.circuit_state.wide_buffer_estimate, cached);
        assert!(displayed_peak_bytes(&mut app.state).unwrap() > before_step);
    }

    #[test]
    fn same_width_estimate_follows_tableau_mps_diagonal_and_grouped_routes() {
        let mut state = AppState::new();
        let mut circuit = Circuit::new(35);
        circuit
            .steps
            .push(vec![Operation::new(Gate::H, vec![0], vec![])]);
        for wire in 1..35 {
            circuit
                .steps
                .push(vec![Operation::new(Gate::CX, vec![wire - 1, wire], vec![])]);
        }
        state.circuit_state.circuit = circuit;
        assert!(estimated_peak_bytes(&state).unwrap() < 1024 * 1024);
        state.circuit_state.circuit.steps.push(vec![Operation::new(
            Gate::ZPow,
            vec![0],
            vec![0.25],
        )]);
        assert!(estimated_peak_bytes(&state).unwrap() < 1024 * 1024);
        // Equivalent fanout preparation invalidates paired-site geometry.
        for step in &mut state.circuit_state.circuit.steps[1..35] {
            step[0].qubits[0] = 0;
        }
        assert!(estimated_peak_bytes(&state).unwrap() < 1024 * 1024);
        state
            .circuit_state
            .circuit
            .steps
            .push(vec![Operation::new(Gate::H, vec![0], vec![])]);
        assert!(estimated_peak_bytes(&state).unwrap() < 1024 * 1024);
        state
            .circuit_state
            .circuit
            .steps
            .push(vec![Operation::new(Gate::CX, vec![0, 34], vec![])]);
        assert!(estimated_peak_bytes(&state).unwrap() >= (1u64 << 35) * 16);
    }

    #[test]
    fn sparse_groups_follow_swaps_and_qft_basis_controls() {
        let op = |gate, wires: &[u32]| Operation::new(gate, wires.to_vec(), vec![]);
        let mut circuit = Circuit::new(256);
        circuit.initial_preps[0] = Some(quantsim_core::types::QubitPrep::Plus);
        circuit.steps = vec![
            vec![op(Gate::CX, &[0, 200])],
            vec![op(Gate::SWAP, &[200, 201])],
            vec![op(Gate::CX, &[201, 202])],
        ];
        assert_eq!(
            quantsim_core::core::grouped::amplitude_bound(&circuit),
            253 * 2 + 8
        );
        let qft = quantsim_core::circuits::load_template("fourier_wave_50").unwrap();
        assert_eq!(quantsim_core::core::grouped::amplitude_bound(&qft), 2 * 50);
    }

    #[test]
    fn fourier_run_counts_inline_shots_and_the_authored_gate_storage() {
        for name in ["fourier_wave_50", "qft_50"] {
            let mut state = AppState::new();
            state.circuit_state.circuit = quantsim_core::circuits::load_template(name).unwrap();
            let circuit = &state.circuit_state.circuit;
            let authored: usize = circuit
                .steps
                .iter()
                .map(|ops| ops.capacity() * size_of::<Operation>())
                .sum();
            assert!(matches!(
                circuit.run_compact_prefix(circuit.steps.len()).unwrap(),
                quantsim_core::core::compact::CompactState::Product(_)
            ));
            let buffers = estimated_peak_bytes(&state).unwrap() - authored as u64;
            assert!(
                (64 * 1024..125 * 1024).contains(&buffers),
                "{name}: {buffers}"
            );
        }
    }

    #[test]
    fn disconnected_phase_pairs_do_not_grow_into_one_factor_and_huge_estimates_saturate() {
        use quantsim_core::types::QubitPrep;
        let mut state = AppState::new();
        let mut circuit = Circuit::new(80);
        circuit.initial_preps.fill(Some(QubitPrep::Plus));
        let phase = |a, b| Operation::new(Gate::CZPow, vec![a, b], vec![0.25]);
        circuit
            .steps
            .push((0..80).step_by(2).map(|i| phase(i, i + 1)).collect());
        assert_eq!(
            quantsim_core::core::grouped::amplitude_bound(&circuit),
            40 * 4
        );
        circuit
            .steps
            .push((1..79).step_by(2).map(|i| phase(i, i + 1)).collect());
        // Closing the chain breaks numerical adjacency, but the graph is a ring.
        circuit
            .steps
            .push(vec![Operation::new(Gate::CX, vec![0, 79], vec![])]);
        let plan = circuit.plan_compact_prefix(circuit.steps.len()).unwrap();
        assert_eq!(plan.method(), CompactMethod::PairedSite);
        state.circuit_state.circuit = circuit;
        assert!(estimated_peak_bytes(&state).unwrap() < 1024 * 1024);

        // Six neighbors cannot fit a two-wire site and its two adjacent sites.
        let circuit = &mut state.circuit_state.circuit;
        for other in [4, 8, 12, 16] {
            circuit.steps.push(vec![Operation::new(
                Gate::FSim, vec![0, other], vec![0.3, 0.4],
            )]);
        }
        assert_eq!(circuit.plan_compact_prefix(circuit.steps.len()).unwrap().method(), CompactMethod::Grouped);
        assert_eq!(estimated_peak_bytes(&state), Some(u64::MAX));
    }

    #[test]
    fn wide_estimate_includes_group_storage_on_first_run_and_rerun() {
        let mut app = QCSimApp::default();
        // A controlled quarter turn on two |+⟩ wires needs the grouped readout.
        app.handle_message(Message::UpdateCircuitFromJson(
            r#"{"num_qubits":64,"steps":[[{"id":"H","qubits":[0]},{"id":"H","qubits":[63]}],[{"id":"CZPow","qubits":[0,63],"params":[0.25]}]]}"#.into(),
        ));
        let before = estimated_peak_bytes(&app.state).unwrap();
        assert!(before > 0);
        app.handle_message(Message::RunSimulation);
        assert!(app.state.ui_state.error_message.is_none());
        let after = estimated_peak_bytes(&app.state).unwrap();
        assert!(after >= before + 64 * size_of::<Complex<f64>>() as u64);
    }
}
