//! This module provides access to the built-in circuit templates.
//!
//! The circuit templates are embedded directly into the `quantsim_core` library
//! at compile time using the `include_dir` crate. This approach ensures that
//! the templates are always available to any consumer of this library (like
//! `quantsim_ui` or integration tests) without needing to worry about relative
//! file paths or a separate distribution of the circuit files.
//!
//! The main components are:
//! - `CIRCUITS_DIR`: A static `Dir` instance that holds the contents of the
//!   `quantsim/quantsim_core/circuits` directory.
//! - `get_circuit_names()`: A function to retrieve the filenames of all
//!   available templates.
//! - `get_circuit()`: A function to retrieve the JSON content of a specific
//!   template by its filename.

use include_dir::{include_dir, Dir};
mod catalyst;
mod catalyst_full;
mod ising;
mod period_finding;
pub mod reversible;
pub use period_finding::inspect::{inspect_modular_block, ModularBlock};

static CIRCUITS_DIR: Dir<'static> = include_dir!("$CARGO_MANIFEST_DIR/circuits");
// The benchmark and editor share the same exported gate schedule.
const SYCAMORE_PATCH: (&str, &str) = (
    "sycamore_patch_16.json",
    include_str!("../examples/sycamore_mps/patch.json"),
);

/// Molecular templates assembled on demand when selected in the editor.
pub fn is_compiled_template(name: &str) -> bool {
    catalyst::NAMES.contains(&name) || catalyst_full::NAMES.contains(&name)
}

/// Retrieves the names of all available circuit templates.
///
/// # Returns
///
/// A vector of strings, where each string is the filename of a circuit template.
pub fn get_circuit_names() -> Vec<String> {
    CIRCUITS_DIR
        .files()
        .filter_map(|f| f.path().file_name())
        .filter_map(|s| s.to_str())
        .chain(std::iter::once(SYCAMORE_PATCH.0))
        .chain(period_finding::NAMES)
        .chain(catalyst::NAMES)
        .chain(catalyst_full::NAMES)
        .chain(std::iter::once(ising::NAME))
        .map(|s| s.to_string())
        .collect()
}

/// Retrieves the JSON content of a specific circuit template by its filename.
///
/// # Arguments
///
/// * `name` - The filename of the circuit template to retrieve (e.g., "bell.json").
///
/// # Returns
///
/// An `Option` containing the JSON string of the circuit if found, otherwise `None`.
pub fn get_circuit(name: &str) -> Option<String> {
    if let Some(json) = catalyst_full::json(name).or_else(|| catalyst::json(name)) {
        return Some(json);
    }
    if name == ising::NAME {
        return Some(ising::JSON.clone());
    }
    if name == SYCAMORE_PATCH.0 {
        return Some(SYCAMORE_PATCH.1.to_owned());
    }
    if let Some(json) = period_finding::json(name) {
        return Some(json);
    }
    CIRCUITS_DIR
        .get_file(name)
        .and_then(|f| f.contents_utf8())
        .map(|s| s.to_string())
}

/// Loads a circuit template and returns a `Circuit` object.
///
/// This is a convenience function that retrieves a circuit template by name
/// and deserializes it into a `Circuit` object ready for simulation.
///
/// # Arguments
///
/// * `name` - The filename of the circuit template to load (without .json extension).
///
/// # Returns
///
/// A `Result` containing the loaded `Circuit` if successful, or an error if
/// the template is not found or cannot be parsed.
///
/// # Examples
///
/// ```rust
/// use quantsim_core::circuits;
///
/// // Load the Bell state circuit
/// let circuit = circuits::load_template("bell").unwrap();
/// ```
pub fn load_template(
    name: &str,
) -> Result<crate::core::circuit::Circuit, Box<dyn std::error::Error>> {
    let json_name = format!("{}.json", name);
    let json_content =
        get_circuit(&json_name).ok_or_else(|| format!("Circuit template '{}' not found", name))?;

    let data: crate::core::circuit::CircuitData = serde_json::from_str(&json_content)?;
    let mut circuit = crate::core::circuit::Circuit::new(data.num_qubits);
    circuit.update_from_data(data)?;
    Ok(circuit)
}

fn inverse_counting_qft(count: usize) -> Vec<Vec<crate::types::Operation>> {
    use crate::{
        circuit::forward_qft_steps,
        types::{Gate, Param},
    };
    let mut inverse = forward_qft_steps(0, count).expect("valid lesson counting register");
    inverse.reverse();
    for op in inverse.iter_mut().flatten() {
        if op.id == Gate::CZPow {
            let Param::Scalar(exponent) = &mut op.params[0];
            *exponent = -*exponent;
        }
    }
    inverse
}
