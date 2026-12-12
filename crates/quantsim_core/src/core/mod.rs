//! # Core
//!
//! The `core` module contains the fundamental building blocks for quantum
//! circuit simulation. This includes components for building circuits, defining
//! quantum gates, and running simulations.
//!
//! ## Modules
//!
//! - `builder`: Provides a `CircuitBuilder` for constructing quantum circuits.
//! - `circuit`: Defines the `Circuit` structure and related components for
//!   representing quantum circuits.
//! - `engine`: Contains the `Simulator` for running quantum circuit simulations.
//! - `gates`: Defines the standard quantum gates and their properties.
//! - `types`: Contains common data structures and type definitions used
//!   throughout the library.

/// Provides a `CircuitBuilder` for constructing quantum circuits.
pub mod builder;
/// Defines the `Circuit` structure and related components.
pub mod circuit;
/// Contains the `Simulator` for running quantum circuit simulations.
pub mod engine;
pub mod compact;
pub mod temporal_marginal;
pub mod paired_site;
pub(crate) mod mps_bound;
/// Compact simulation of independent groups of entangled wires.
pub mod grouped;
/// Product-state simulation of separable circuit prefixes.
pub mod product_state;
pub(crate) mod scaled_amplitude;
/// Schmidt rank and entanglement entropy of a small dense pure state.
pub mod schmidt;
/// Packed stabilizer simulation of Clifford circuit prefixes.
pub mod stabilizer;
/// Pretty-printing formatters for matrices and state vectors.
pub mod formatters;
/// Defines the standard quantum gates and their properties.
pub mod gates;
/// Contains gate matrix construction logic.
/// Contains common data structures and type definitions.
pub mod types;
pub mod z_parity;
pub mod endian_utils;

pub(crate) mod walsh;

/// Bounded expectation and gradient contraction for parity phases and X mixers.
pub mod parity_network;

/// Pauli expectations and gradients using input-state constraints.
pub mod pauli_response;

/// Exact restriction of Pauli strings to an affine computational-basis sector.
pub mod pauli_sector;
