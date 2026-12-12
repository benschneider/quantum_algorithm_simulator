use super::{
    CircuitState, CustomGateEditorState, InitialStateEditorState, SimulationState, UIState,
};
use quantsim_core::circuits;

/// The `AppState` struct is the top-level container for all application
/// state. It is the single source of truth for the application, and it is
/// passed to all UI and event handler functions.
///
/// The `AppState` is composed of several sub-states, each of which is
/// responsible for a specific part of the application's state. This
/// separation of concerns makes the application easier to reason about and
/// maintain.
#[derive(Debug)]
pub struct AppState {
    pub circuit_state: CircuitState,
    pub(crate) molecular_history_warning_mib: u64,
    pub(crate) molecular_run: crate::handlers::circuit_grid_handler::molecular_run::Run,
    #[cfg(not(target_arch = "wasm32"))]
    pub(crate) molecular_expansion: Option<crate::handlers::circuit_grid_handler::molecular_expansion::Pending>,
    /// The state of the user interface.
    pub ui_state: UIState,
    /// The state of the simulation.
    pub simulation_state: SimulationState,
    /// The state of the initial state editor.
    pub initial_state_editor_state: InitialStateEditorState,
    /// The state of the custom gate editor.
    pub custom_gate_editor_state: CustomGateEditorState,
    /// Filenames and editable JSON. Compiled molecular templates begin with empty
    /// content and resolve through the core catalog when opened.
    pub template_circuits: Vec<(String, String)>,
}

impl AppState {
    pub fn molecular_expansion_pending(&self) -> bool {
        #[cfg(not(target_arch = "wasm32"))]
        { self.molecular_expansion.is_some() }
        #[cfg(target_arch = "wasm32")]
        { false }
    }

    /// Estimate the major simulation buffers for a full editor run, including
    /// any previous readout held during replacement. Process RSS also includes
    /// the UI, allocator and runtime. Saturates at `u64::MAX`.
    pub fn estimated_run_buffer_bytes(&self) -> Option<u64> {
        super::memory_estimate::estimated_peak_bytes(self)
    }

    /// Keep a complete phase index when the waveform only needs a window and the
    /// compiled workspace is cheaper than a full editor readout. Experiment
    /// observables currently consume the explicit state vector.
    pub(crate) fn indexed_phase_workspace(&self, step_count: usize) -> Option<u64> {
        let circuit = &self.circuit_state.circuit;
        let workspace =
            quantsim_core::circuit::PhaseIndex::full_workspace_bytes(circuit, step_count)?;
        self.prefers_indexed_phase(workspace).then_some(workspace)
    }

    pub(crate) fn prefers_indexed_phase(&self, workspace: u64) -> bool {
        let Some(outcomes) =
            CircuitState::dense_amplitude_count(self.circuit_state.circuit.num_qubits)
        else {
            return false;
        };
        let dense_bytes = outcomes
            * (size_of::<nalgebra::Complex<f32>>() + size_of::<f32>() + size_of::<usize>());
        outcomes > super::simulation_state::WAVEFORM_POINTS
            && self.ui_state.experiment.is_none()
            && workspace < dense_bytes as u64
    }

    pub(crate) fn cut_crosses_gate(&self, step: usize, operation_index: usize) -> bool {
        let ui = &self.ui_state;
        ui.show_results_window
            && ui.results_view == super::ui_state::ResultsView::EntanglementCut
            && step == ui.current_timestep
            && self.simulation_state.cut.as_ref().is_some_and(|cut| {
                cut.step == step
                    && cut.order == ui.cut_order
                    && Some(cut.left_sites) == ui.cut_left_sites
                    && cut.crossing_gates.binary_search(&operation_index).is_ok()
            })
    }

    /// Creates a new `AppState` with default values.
    pub fn new() -> Self {
        // Generate large chemistry propagators only when their template is opened.
        let templates = circuits::get_circuit_names()
            .into_iter()
            .map(|name| {
                let json = if circuits::is_compiled_template(&name) {
                    String::new()
                } else {
                    circuits::get_circuit(&name).unwrap_or_default()
                };
                (name, json)
            })
            .collect();

        let circuit_state = CircuitState::default();
        let num_qubits = circuit_state.circuit.num_qubits;

        Self {
            circuit_state,
            molecular_history_warning_mib: crate::components::circuit_controls::DEFAULT_WARNING_MIB,
            molecular_run: Default::default(),
            #[cfg(not(target_arch = "wasm32"))]
            molecular_expansion: None,
            ui_state: Default::default(),
            simulation_state: Default::default(),
            initial_state_editor_state: InitialStateEditorState::closed(num_qubits),
            custom_gate_editor_state: CustomGateEditorState::new(),
            template_circuits: templates,
        }
    }
}

impl Default for AppState {
    fn default() -> Self {
        Self::new()
    }
}
