use quantsim_core::core::circuit::{CheckRegion, Circuit};
use smallvec::smallvec;
use quantsim_core::circuits::{inspect_modular_block, ModularBlock};
use nalgebra::{Complex, DMatrix};
use quantsim_core::core::types::{Gate, GateMatrix, Operation};
use quantsim_core::circuits::reversible::ReversibleTable;

/// A basis-input walkthrough of a student-expanded block (independent of the quantum readout).
#[derive(Debug)]
pub(crate) struct ReversibleTrace {
    pub start: usize,
    pub wires: Vec<u32>,
    pub table: ReversibleTable,
    pub gates: Vec<Vec<Operation>>,
    pub checked_outputs: std::sync::OnceLock<Vec<Option<usize>>>,
}

impl ReversibleTrace {
    pub fn values_after(&self, input: usize, gate_count: usize) -> usize {
        let mut value = input;
        let bit = |wire| 1usize << self.wires.binary_search(&wire).expect("wire in this block");
        for op in self.gates.iter().take(gate_count).flatten() {
            if let Some((controls, target, Gate::X)) = op.controlled_action() {
                if controls.iter().all(|&q| value & bit(q) != 0) {
                    value ^= bit(target);
                }
            } else {
                debug_assert_eq!(op.id, Gate::X);
                value ^= bit(op.qubits[0]);
            }
        }
        value
    }

    /// Replay just the expanded block on each basis input, independent of the editor state.
    pub fn check_outputs(&self) -> &[Option<usize>] {
        self.checked_outputs.get_or_init(|| {
            let mut block = Circuit::new(self.wires.len());
            block.steps = self.gates.clone();
            for op in block.steps.iter_mut().flatten() {
                for wire in &mut op.qubits {
                    *wire = self.wires.binary_search(wire).expect("wire in this block") as u32;
                }
            }
            (0..self.table.outputs().len()).map(|input| {
                for (bit, prep) in block.initial_preps.iter_mut().enumerate() {
                    *prep = (input & (1 << bit) != 0).then_some(quantsim_core::types::QubitPrep::One);
                }
                let readout = block.run_readout_prefix(block.steps.len());
                let state = readout.final_state_vector?;
                state.iter().position(|z| *z == Complex::new(1., 0.))
            }).collect()
        })
    }

    fn matches(&self, circuit: &Circuit) -> bool {
        circuit
            .steps
            .get(self.start..self.start + self.gates.len())
            .is_some_and(|steps| {
                steps.iter().zip(&self.gates).all(|(actual, expected)| {
                    actual
                        .iter()
                        .filter(|op| op.qubits.iter().any(|q| self.wires.contains(q)))
                        .eq(expected)
                })
            })
    }
}

#[derive(Debug)]
struct CircuitFold {
    start: usize,
    end: usize,
    /// Sections already own their labels. Only the verified arithmetic hint is cached.
    modular_label: Option<String>,
}

impl CircuitFold {
    fn modular_label(circuit: &Circuit, start: usize, end: usize) -> Option<String> {
        inspect_modular_block(circuit, start - 1)
            .filter(|b| b.elementary_step == Some((1, end - start + 1)))
            .map(|b| format!("×{}", b.multiplier))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct StepMarker {
    pub availability: super::simulation_state::StepAvailability,
    /// Largest estimated workspace among the groups needed for this step.
    pub required_bytes: Option<u64>,
}

/// Cached admission checks for the active walkthrough budget.
#[derive(Debug, Default)]
pub(crate) struct WalkthroughPreview {
    /// Number of leading columns screened successfully.
    pub steps: usize,
    /// Every column was screened and no group still needs a runtime trial.
    pub complete: bool,
    /// Largest admitted workspace, including a conservative bound for confirmed MPS fits.
    pub peak_bytes: u64,
}

/// The `CircuitState` struct contains all the state related to the quantum
/// circuit itself. This includes the circuit definition, the number of qubits,
/// and the number of timesteps.
///
/// This struct also provides methods for manipulating the circuit, such as
/// placing, moving, and deleting gates. These methods are called by the
/// message handlers in response to user actions.
#[derive(Debug)]
pub struct CircuitState {
    pub circuit: Circuit,
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) molecular_history: super::molecular_history::MolecularHistory,
    pub(crate) walkthrough_preview: WalkthroughPreview,
    pub(crate) walkthrough_steps: std::collections::BTreeMap<usize, StepMarker>,
    /// Derived drawing data, shared by both layout views until a circuit edit.
    pub(crate) inferred_check_regions: Option<Vec<CheckRegion>>,
    pub(crate) modular_block_cache: Option<(usize, Option<ModularBlock>)>,
    // One-based inclusive display ranges, outermost first for a shared start.
    folded_ranges: Vec<CircuitFold>,
    pub(crate) group_molecular_gates: bool,
    /// Absolute column inside the single group currently opened in the grid.
    pub(crate) open_molecular_column: Option<usize>,
    pub(crate) reversible_traces: Vec<ReversibleTrace>,
    pub num_qubits: usize,
    pub num_timesteps: usize,
    /// Copied into each new Custom operation so its circuit JSON is self-contained.
    pub(crate) palette_custom_matrix: DMatrix<Complex<f32>>,
    /// Reused while painting the editor between messages. Retained readout
    /// storage is counted separately because playback can replace it.
    pub(crate) wide_buffer_estimate: Option<super::memory_estimate::WideBufferEstimate>,
}

impl CircuitState {
    /// Offset of the left edge of the currently visible circuit page.
    pub(crate) fn display_column_offset(&self) -> usize {
        #[cfg(not(target_arch = "wasm32"))]
        { self.molecular_history_page_start() - 1 }
        #[cfg(target_arch = "wasm32")]
        { 0 }
    }

    pub(crate) fn streamed_read_only(&self) -> bool {
        #[cfg(not(target_arch = "wasm32"))]
        { self.molecular_history.evicted > 0 || self.recorded_page_visible() }
        #[cfg(target_arch = "wasm32")]
        { false }
    }

    pub(crate) fn recorded_page_visible(&self) -> bool {
        #[cfg(not(target_arch = "wasm32"))]
        { self.molecular_history.view.is_some() }
        #[cfg(target_arch = "wasm32")]
        { false }
    }


    pub(crate) fn reversible_trace_at(
        &self,
        row: usize,
        column: usize,
    ) -> Option<&ReversibleTrace> {
        self.reversible_traces.iter().find(|trace| {
            let Some(gates) = column
                .checked_sub(trace.start)
                .and_then(|i| trace.gates.get(i))
            else {
                return false;
            };
            let selected = if gates.is_empty() {
                trace.wires.first().is_some_and(|&q| q as usize == row)
            } else {
                gates
                    .iter()
                    .any(|op| op.qubits.iter().any(|&q| q as usize == row))
            };
            selected && trace.matches(&self.circuit)
        })
    }

    pub(crate) fn retime_reversible_traces(
        &mut self,
        column: usize,
        removed: usize,
        inserted: usize,
    ) {
        self.reversible_traces.retain_mut(|trace| {
            if trace.start + trace.gates.len() <= column {
                return true;
            }
            if trace.start >= column + removed {
                trace.start = trace.start - removed + inserted;
                return true;
            }
            false
        });
    }

    /// Only the outermost folds occupy columns. Keep nested folds for when the parent opens.
    pub fn visible_folds(&self) -> Vec<(usize, usize)> {
        let mut outer = Vec::new();
        let mut last_end = 0;
        for fold in &self.folded_ranges {
            if fold.start > last_end {
                outer.push((fold.start, fold.end));
                last_end = fold.end;
            }
        }
        outer
    }

    /// Display-only groups stop at authored section edges and deferred columns.
    /// Anchoring every 16 columns keeps group boundaries stable as the window moves.
    pub(crate) fn grid_folds(&self) -> (Vec<(usize, usize)>, Vec<(usize, usize)>) {
        let mut folds = if self.recorded_page_visible() { Vec::new() } else { self.visible_folds() };
        let mut groups = Vec::new();
        if self.group_molecular_gates || self.streamed_read_only() {
            let offset = self.display_column_offset();
            let mut first = 1;
            let steps = &self.circuit.steps;
            while first <= steps.len() {
                let explicit = |step: usize| !steps[step - 1].is_empty()
                    && steps[step - 1].iter().all(|op| op.evolution.is_none());
                if !explicit(first) {
                    first += 1;
                    continue;
                }
                let section = self.circuit.sections.partition_point(|s| s.end < first);
                let section_end = self.circuit.sections.get(section).map_or(steps.len(), |s| {
                    if first < s.start { s.start - 1 } else { s.end }
                });
                let limit = (first + 15 - ((offset + first - 1) % 16)).min(section_end).min(steps.len());
                let end = (first + 1..=limit).find(|&s| !explicit(s)).map_or(limit, |s| s - 1);
                if end > first && !folds.iter().any(|&(s, e)| first <= e && s <= end) {
                    let open = self.open_molecular_column.is_some_and(|s| (offset + first..=offset + end).contains(&s));
                    if !open {
                        groups.push((first, end));
                    }
                }
                first = end + 1;
            }
            folds.extend_from_slice(&groups);
            folds.sort_unstable();
        }
        (folds, groups)
    }

    fn fold_index(&self, start: usize, end: usize) -> Option<usize> {
        self.folded_ranges
            .iter()
            .position(|f| (f.start, f.end) == (start, end))
    }

    /// Includes child ranges hidden underneath a folded parent.
    pub fn is_folded(&self, start: usize, end: usize) -> bool {
        self.fold_index(start, end).is_some()
    }

    /// Use the current section title, including after a run refreshes automatic sections.
    pub fn fold_label(&self, start: usize, end: usize) -> Option<&str> {
        let fold = &self.folded_ranges[self.fold_index(start, end)?];
        self.circuit
            .section_at(start)
            .filter(|section| (section.start, section.end) == (start, end))
            .map(|section| section.label.as_str())
            .or(fold.modular_label.as_deref())
    }

    pub(crate) fn toggle_fold(&mut self, start: usize, end: usize) {
        if start == 0 || start >= end || end > self.circuit.steps.len() {
            return;
        }
        if let Some(i) = self.fold_index(start, end) {
            self.folded_ranges.remove(i);
            return;
        }

        let is_section = self
            .circuit
            .section_at(start)
            .is_some_and(|section| (section.start, section.end) == (start, end));
        let modular_label = if is_section {
            None
        } else {
            CircuitFold::modular_label(&self.circuit, start, end)
        };

        // A new choice takes precedence over a partially overlapping range.
        self.folded_ranges.retain(|f| {
            f.end < start
                || end < f.start
                || (f.start <= start && end <= f.end)
                || (start <= f.start && f.end <= end)
        });
        self.folded_ranges.push(CircuitFold {
            start,
            end,
            modular_label,
        });
        self.folded_ranges
            .sort_unstable_by_key(|f| (f.start, std::cmp::Reverse(f.end)));
    }

    /// Keep disjoint folds with their original columns. Expose an edit inside a fold.
    pub(crate) fn retime_folds(&mut self, column: usize, removed: usize, inserted: usize) {
        self.folded_ranges.retain_mut(|f| {
            if f.end <= column {
                return true;
            }
            if f.start <= column + removed {
                return false;
            }
            f.start = f.start - removed + inserted;
            f.end = f.end - removed + inserted;
            true
        });
    }

    /// Editing a column can invalidate the proof for a subsequent multiplication.
    /// An ordinary user-selected range still identifies the same columns.
    pub(crate) fn refresh_fold_labels(&mut self, first_step: usize) {
        let circuit = &self.circuit;
        self.folded_ranges.retain_mut(|fold| {
            if fold.end < first_step || fold.modular_label.is_none() {
                return true;
            }
            fold.modular_label = CircuitFold::modular_label(circuit, fold.start, fold.end);
            fold.modular_label.is_some()
        });
    }

    pub(crate) fn clear_folds(&mut self) {
        self.folded_ranges.clear();
    }

    /// Reuse the verified permutation while repainting an open inspector.
    pub(crate) fn circuit_and_block(
        &mut self,
        column: Option<usize>,
    ) -> (&Circuit, Option<&ModularBlock>) {
        let Some(col) = column else {
            return (&self.circuit, None);
        };
        if self.modular_block_cache.as_ref().map(|v| v.0) != Some(col) {
            self.modular_block_cache = Some((col, inspect_modular_block(&self.circuit, col)));
        }
        (
            &self.circuit,
            self.modular_block_cache
                .as_ref()
                .and_then(|(_, block)| block.as_ref()),
        )
    }

    pub const MAX_DENSE_QUBITS: usize = 21;

    /// Only the dense simulator and its amplitude editor enumerate basis states.
    pub(crate) fn dense_amplitude_count(num_qubits: usize) -> Option<usize> {
        (num_qubits <= Self::MAX_DENSE_QUBITS).then(|| 1usize << num_qubits)
    }

    /// Places a gate on the circuit grid.
    ///
    /// # Arguments
    ///
    /// * `gate_id` - The ID of the gate to place.
    /// * `row` - The row (qubit) to place the gate on.
    /// * `col` - The column (timestep) to place the gate on.
    pub fn place_gate(&mut self, gate_id: Gate, row: usize, col: usize) -> bool {
        log::debug!("Placing gate '{:?}' at ({}, {})", gate_id, row, col);
        if col >= self.circuit.steps.len() {
            return false;
        }

        if let Some(meta) = self.circuit.registry.get_meta(&gate_id) {
            let arity = meta.arity;
            let mut qubits = smallvec![row as u32];
            match arity {
                quantsim_core::core::types::Arity::OneQ => {}
                quantsim_core::core::types::Arity::TwoQ => {
                    if row + 1 < self.num_qubits {
                        qubits.push((row + 1) as u32);
                    } else {
                        log::warn!("Not enough qubits to place a two-qubit gate at row {}", row);
                        return false;
                    }
                }
                quantsim_core::core::types::Arity::ThreeQ => {
                    if row + 2 < self.num_qubits {
                        qubits.push((row + 1) as u32);
                        qubits.push((row + 2) as u32);
                    } else {
                        log::warn!(
                            "Not enough qubits to place a three-qubit gate at row {}",
                            row
                        );
                        return false;
                    }
                }
            }

            // Check for collisions
            for q in &qubits {
                for op in &self.circuit.steps[col] {
                    if op.qubits.contains(q) {
                        log::warn!("Collision detected at timestep {}, qubit {}", col, q);
                        return false;
                    }
                }
            }

            let params = smallvec![quantsim_core::core::types::Param::Scalar(0.0); meta.parameter_labels().len()];

            let op = quantsim_core::core::types::Operation {
                id: gate_id.clone(),
                name: None,
                params,
                qubits,
                evolution: None,
                matrix: (gate_id == Gate::Custom)
                    .then(|| Box::new(GateMatrix::BigEndian(self.palette_custom_matrix.clone()))),
            };
            self.circuit.steps[col].push(op);
            return true;
        }
        false
    }

    /// Places a multi-qubit gate on the circuit grid.
    ///
    /// # Arguments
    ///
    /// * `gate_id` - The ID of the gate to place.
    /// * `qubits` - The qubits to place the gate on.
    /// * `col` - The column (timestep) to place the gate on.
    pub fn place_multi_qubit_gate(&mut self, gate_id: Gate, qubits: Vec<usize>, col: usize) -> bool {
        log::debug!(
            "Placing multi-qubit gate '{:?}' at col {} on qubits {:?}",
            gate_id,
            col,
            qubits
        );
        if col >= self.circuit.steps.len() {
            return false;
        }

        if let Some(meta) = self.circuit.registry.get_meta(&gate_id) {
            // Basic validation
            // if meta.arity as usize != qubits.len() {
            //     log::warn!(
            //         "Arity mismatch for gate '{}'. Expected {}, got {}.",
            //         gate_id,
            //         meta.arity as usize,
            //         qubits.len()
            //     );
            //     return false;
            // }

            // Check for collisions
            for q in &qubits {
                for op in &self.circuit.steps[col] {
                    if op.qubits.contains(&(*q as u32)) {
                        log::warn!("Collision detected at timestep {}, qubit {}", col, q);
                        return false;
                    }
                }
            }

            let params = smallvec![quantsim_core::core::types::Param::Scalar(0.0); meta.parameter_labels().len()];

            let op = quantsim_core::core::types::Operation {
                id: gate_id.clone(),
                name: None,
                params,
                qubits: qubits.into_iter().map(|q| q as u32).collect(),
                evolution: None,
                matrix: None,
            };
            self.circuit.steps[col].push(op);
            return true;
        }
        false
    }

    /// Moves a gate from one position to another on the circuit grid.
    ///
    /// # Arguments
    ///
    /// * `from_row` - The row (qubit) to move the gate from.
    /// * `from_col` - The column (timestep) to move the gate from.
    /// * `_to_row` - The row (qubit) to move the gate to (currently unused).
    /// * `to_col` - The column (timestep) to move the gate to.
    pub fn move_gate(&mut self, from_row: usize, from_col: usize, _to_row: usize, to_col: usize) -> bool {
        if from_col < self.circuit.steps.len() && to_col < self.circuit.steps.len() {
            if let Some(op) = self.delete_gate(from_row, from_col) {
                self.circuit.steps[to_col].push(op);
                // Note: This doesn't handle multi-qubit gates correctly yet.
                // It also doesn't update the row.
                return true;
            }
        }
        false
    }

    /// Deletes a gate from the circuit grid.
    ///
    /// # Arguments
    ///
    /// * `row` - The row (qubit) of the gate to delete.
    /// * `col` - The column (timestep) of the gate to delete.
    ///
    /// # Returns
    ///
    /// An `Option` containing the deleted gate, or `None` if no gate was found.
    pub fn delete_gate(&mut self, row: usize, col: usize) -> Option<quantsim_core::core::types::Operation> {
        if col < self.circuit.steps.len() {
            if let Some(index) = self.circuit.steps[col]
                .iter()
                .position(|op| op.qubits.contains(&(row as u32)))
            {
                return Some(self.circuit.steps[col].remove(index));
            }
        }
        None
    }
}

impl Default for CircuitState {
    fn default() -> Self {
        let num_qubits = 2;
        let num_timesteps = 10;
        let mut circuit = Circuit::new(num_qubits);
        circuit.steps.resize(num_timesteps, Vec::new());
        Self {
            circuit,
            #[cfg(not(target_arch = "wasm32"))]
            molecular_history: Default::default(),
            num_qubits,
            num_timesteps,
            palette_custom_matrix: DMatrix::identity(2, 2),
            wide_buffer_estimate: None,
            walkthrough_steps: Default::default(),
            walkthrough_preview: Default::default(),
            inferred_check_regions: None,
            modular_block_cache: None,
            folded_ranges: Vec::new(),
            group_molecular_gates: false,
            open_molecular_column: None,
            reversible_traces: Vec::new(),
        }
    }
}

#[cfg(test)]
mod fold_tests {
    use super::*;
    use crate::{messages::Message, QCSimApp};

    #[test]
    fn nested_ranges_remain_folded_when_parent_reopens() {
        let mut state = CircuitState::default();
        for (a, b) in [(2, 3), (5, 6), (2, 6), (8, 9)] {
            state.toggle_fold(a, b);
        }
        assert_eq!(state.visible_folds(), [(2, 6), (8, 9)]);
        assert!(state.is_folded(2, 3));
        state.toggle_fold(2, 6);
        assert_eq!(state.visible_folds(), [(2, 3), (5, 6), (8, 9)]);
        state.toggle_fold(3, 5);
        assert_eq!(state.visible_folds(), [(3, 5), (8, 9)]);
        for (a, b) in [(0, 3), (4, 4), (5, 4), (3, 11)] {
            state.toggle_fold(a, b);
        }
        assert_eq!(state.visible_folds(), [(3, 5), (8, 9)]);
    }

    #[test]
    fn expanding_a_sibling_opens_its_parent_and_preserves_other_folds_in_both_orders() {
        for (first_col, first_span, second_col, shifted_span, symbol) in [
            (1, (2, 10), 10, (2, 10), "×2"),
            (2, (3, 8), 1, (11, 16), "×4"),
        ] {
            let mut app = QCSimApp::default();
            app.handle_message(Message::LoadTemplate("period_finding_15.json".into()));
            app.handle_message(Message::ExpandModularBlock { column: first_col });
            let section = app.state.circuit_state.circuit.sections[1].clone();
            let qft = app.state.circuit_state.circuit.sections[2].clone();
            for (start, end) in [
                first_span,
                (section.start, section.end),
                (qft.start, qft.end),
            ] {
                app.handle_message(Message::ToggleCircuitFold { start, end });
            }
            app.handle_message(Message::ExpandModularBlock { column: second_col });
            assert_eq!(
                app.state.circuit_state.visible_folds(),
                [shifted_span, (17, 24)]
            );
            assert_eq!(
                app.state
                    .circuit_state
                    .fold_label(shifted_span.0, shifted_span.1),
                Some(symbol)
            );
            assert_eq!(
                app.state.circuit_state.fold_label(17, 24),
                Some("Inverse Fourier transform")
            );
            assert_eq!(app.state.ui_state.current_timestep, second_col + 1);

            // Editing a spectator ahead of the folded block keeps its verified label.
            app.handle_message(Message::DeleteGate(8, 0));
            assert_eq!(
                app.state
                    .circuit_state
                    .fold_label(shifted_span.0, shifted_span.1),
                Some(symbol)
            );
            app.handle_message(Message::ToggleCircuitFold { start: 20, end: 21 });
            // Editing the preparation breaks the arithmetic explanation while
            // the QFT section and its nested ordinary time range are still valid.
            app.handle_message(Message::DeleteGate(0, 0));
            assert!(!app
                .state
                .circuit_state
                .is_folded(shifted_span.0, shifted_span.1));
            assert!(app.state.circuit_state.is_folded(17, 24));
            assert!(app.state.circuit_state.is_folded(20, 21));
        }
    }

    #[test]
    fn folding_an_expansion_preserves_simulation_navigation_and_saved_circuit() {
        let mut app = QCSimApp::default();
        app.handle_message(Message::LoadTemplate("period_finding_15.json".into()));
        app.handle_message(Message::ExpandModularBlock { column: 1 });
        let step = app.state.ui_state.current_timestep;
        let probabilities = app.state.simulation_state.wire_one_probabilities.clone();
        let circuit_json = |state: &CircuitState| {
            serde_json::to_string(&quantsim_core::circuit::CircuitData::from(
                state.circuit.clone(),
            ))
            .unwrap()
        };
        let before = circuit_json(&app.state.circuit_state);
        app.handle_message(Message::ToggleCircuitFold { start: 2, end: 10 });
        assert_eq!(app.state.circuit_state.fold_label(2, 10), Some("×2"));
        assert_eq!(step, app.state.ui_state.current_timestep);
        assert_eq!(
            probabilities,
            app.state.simulation_state.wire_one_probabilities
        );
        assert_eq!(before, circuit_json(&app.state.circuit_state));

        app.handle_message(Message::ToggleCircuitFold { start: 2, end: 11 });
        app.handle_message(Message::ReadInspectorStep(4));
        assert_eq!(app.state.ui_state.current_timestep, 4);
        assert_eq!(app.state.circuit_state.visible_folds(), [(2, 11)]);
        assert_eq!(
            app.state.circuit_state.fold_label(2, 11),
            Some("Controlled modular powers")
        );
        app.handle_message(Message::ToggleCircuitFold { start: 2, end: 11 });
        app.handle_message(Message::UpdateCircuitFromJson("bad json".into()));
        assert_eq!(app.state.circuit_state.visible_folds(), [(2, 10)]);
        app.handle_message(Message::ChangeTimesteps(5));
        assert!(app.state.circuit_state.visible_folds().is_empty());
        app.handle_message(Message::ToggleCircuitFold { start: 1, end: 4 });
        app.handle_message(Message::UpdateCircuitFromJson(before));
        assert!(app.state.circuit_state.visible_folds().is_empty());
        app.handle_message(Message::ToggleCircuitFold { start: 2, end: 10 });
        // An occupied cell rejects the placement and the old fold is still valid.
        app.handle_message(Message::PlaceGate(Gate::H, 4, 1));
        assert_eq!(app.state.circuit_state.visible_folds(), [(2, 10)]);
        app.handle_message(Message::DeleteGate(4, 1));
        assert!(app.state.circuit_state.visible_folds().is_empty());
    }
}
