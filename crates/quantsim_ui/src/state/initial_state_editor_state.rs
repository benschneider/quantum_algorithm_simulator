use nalgebra::Complex;
use quantsim_core::circuit::Circuit;

use super::pagination::PaginationState;
use super::CircuitState;

/// Represents the state of the initial state editor.
#[derive(Clone, Debug, PartialEq)]
pub struct InitialStateEditorState {
    pub state_vector: Vec<Complex<f32>>,
    pub num_qubits: usize,
    pub pagination: PaginationState,
    pub page_input_text: String,
}

impl InitialStateEditorState {
    pub(crate) fn from_circuit(circuit: &Circuit, open: bool) -> Self {
        if !open {
            return Self::closed(circuit.num_qubits);
        }
        let mut editor = Self::new(circuit.num_qubits);
        if let Some(vector) = &circuit.initial_state {
            if vector.len() == editor.state_vector.len() {
                editor.state_vector.copy_from_slice(vector);
            }
        }
        editor
    }

    /// A closed editor retains the register width without a duplicate amplitude vector.
    pub(crate) fn closed(num_qubits: usize) -> Self {
        Self::with_vector(num_qubits, Vec::new())
    }

    /// Wide circuits use per-wire preparations and have no amplitude editor buffer.
    pub fn new(num_qubits: usize) -> Self {
        let count = CircuitState::dense_amplitude_count(num_qubits).unwrap_or(0);
        let mut vector = vec![Complex::new(0.0, 0.0); count];
        if !vector.is_empty() {
            vector[0] = Complex::new(1.0, 0.0);
        }
        Self::with_vector(num_qubits, vector)
    }

    fn with_vector(num_qubits: usize, vector: Vec<Complex<f32>>) -> Self {
        let total_amplitudes = vector.len();
        let entries_per_page = 20; // As specified in the instructions
        let pagination = PaginationState::new(total_amplitudes, entries_per_page);
        let page_input_text = pagination.current_page.to_string(); // Capture before move
        Self {
            state_vector: vector,
            num_qubits,
            pagination,
            page_input_text,
        }
    }
}

impl Default for InitialStateEditorState {
    fn default() -> Self {
        Self::new(1) // Simply call new, which now handles page_input_text initialization
    }
}
