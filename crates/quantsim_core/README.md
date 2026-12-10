# quantsim_core

[![License](https://img.shields.io/badge/license-MIT%2FApache--2.0-informational?style=flat-square)](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/COPYRIGHT.md)
![Rust](https://img.shields.io/badge/Rust-orange?logo=rust)

A pure Rust library for quantum circuit simulation. This crate provides the core simulation engine for quantum computing, designed to be portable and reusable without any UI dependencies.

## Features

- **Pure Rust Implementation**: No UI dependencies, making it suitable for integration into any Rust project
- **Comprehensive Gate Library**: Support for standard quantum gates including single-qubit, multi-qubit, and parametric gates
- **Custom Gate Support**: Define your own unitary gates programmatically
- **Embedded Circuit Templates**: Built-in quantum algorithm examples (Bell states, Grover's algorithm, QFT, etc.)
- **Parallel Execution**: Uses Rayon for efficient parallelization of computationally intensive operations
- **Introspection API**: Detailed per-timestep snapshots of quantum state evolution
- **JSON Serialization**: Easy circuit persistence and sharing

On macOS, the optional Cargo feature `accelerate-gemm` uses Apple Accelerate for large complex matrix products in block amplitude queries. The existing Rayon pool splits the output into tiles. For a fixed worker comparison, set `VECLIB_MAXIMUM_THREADS=1` before starting the process and set `RAYON_NUM_THREADS` to the desired worker count. Accelerate can use additional scratch memory, and its summation order can change floating-point rounding. Other platforms use the portable kernel.

## Usage

Add this to your `Cargo.toml`:

```toml
[dependencies]
quantsim_core = "0.4.6"
```

### Basic Example

```rust
use quantsim_core::{circuit::RunOptions, CircuitBuilder};

let mut builder = CircuitBuilder::new(2);
builder.h(0).next_step().cx(0, 1);
let result = builder.build().run(&RunOptions::default());
assert!(result.diagnostics.is_empty());
assert!((result.final_probabilities[0b11] - 0.5).abs() < 1e-6);
```

### Independent circuit evaluations (current checkout)

Use `evaluate_batch` when the inputs are available together. Each callback receives its input index and circuit, and can choose a solver, prefix, seed and readout. Results stay in input order, including per-circuit errors. Native execution shares the current Rayon pool and limits the number of active callbacks. Individual solvers can use other workers in the pool. WebAssembly executes sequentially.

```rust
use quantsim_core::circuit::{Circuit, evaluate_batch};
use std::num::NonZeroUsize;

let circuits = [Circuit::new(4), Circuit::new(8)];
let results = evaluate_batch(
    &[&circuits[0], &circuits[1]], NonZeroUsize::new(2).unwrap(),
    |_, circuit| circuit.run_compact_prefix_with_method(circuit.steps.len()),
);
assert!(results.iter().all(Result::is_ok));
```

This example retains both final states. To limit temporary memory, return the desired readout from the callback and release the state there. The concurrency limit does not bound the size of the returned results.

For independent frames of conditional Ry angles, `ry_preparation::RyPreparation::evaluate_batch` accepts borrowed angle slices and the same concurrency limit. Each lane reuses its Ry/CX layout across frames of equal width within the call. The callback can return a state or readout. Invalid frames return an error at their original index. For a sequence where each input depends on the preceding output, keep one `RyPreparation` and call `update` as each frame becomes available.

### Compact circuit readout (current checkout)

`Circuit::run` and `run_prefix` use a dense state vector. For a wide circuit, select one of the compact methods below. For example, the [512-wire phase echo](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/crates/quantsim_core/circuits/phase_echo_512.json) works with `run_product_prefix`, and the [1,024-wire entangled blocks](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/crates/quantsim_core/circuits/grouped_blocks_1024.json) work with `run_grouped_prefix`.

`circuit.run_stabilizer_prefix(step_count)` accepts per-wire preparations and the built-in H, SqrtZ (S), CX, CZ, X, Y, and Z gates. Call `state.probability_one(wire)` for an exact wire probability or `state.sample_wide(shots, seed)` for full-width joint samples, with q0 at bit zero. For registers of up to 128 wires, `state.sample(shots, seed)` returns samples packed into `u128`. See the [50-wire GHZ example](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/crates/quantsim_core/src/core/stabilizer.rs).

The native GHZ50 test measured **28,264 bytes of peak additional live heap** on Apple Silicon after circuit construction, including evolution, all 50 wire probabilities, sampling scratch space, and 1,024 returned samples. To reproduce from the workspace root, run `cargo test --manifest-path crates/quantsim_core/Cargo.toml --test stabilizer_scale -- --nocapture`.

`Circuit::run_compact_prefix` automatically plans and executes a compact state. To inspect the route first, call `let plan = circuit.plan_compact_prefix(depth)?;`, read `plan.method()`, then call `plan.execute()?`. The plan borrows the circuit and carries its validated prefix and any inferred pair layout into execution. `ProductOrGrouped` means that controlled gates must be checked against the evolving wire states. Paired-site MPS recognizes zero-input H/CX Bell pairs linked in a single path by one same-leg CZPow per edge, with optional ZPow phases on prepared pairs. The planner also estimates tensor storage and dense group growth for local gates on a paired-site layout. Both MPS routes support wide basis-address readout and reproducible joint sampling.

For a grouped candidate, the wide editor can also call `circuit.monomial_readout_with_budget(depth, bytes)`. It accepts a product preparation followed by supported phase and reversible gates when it can certify the output distribution. It retains the phases for `amplitude_wide`, gives exact wire probabilities and samples joint outcomes. A supported terminal Hadamard layer combines the amplitudes whose phases can interfere. Full Run, the budgeted walkthrough and the RAM estimate share this readout decision. [Selection criteria and measurements](https://github.com/benschneider/quantum_algorithm_simulator/blob/main/docs/solver-selection.md)

The Ising VQE example takes the requested readouts up front. Run `vqe_energy_probe auto` for the energy and gradient, or `auto-state` to prepare the MPS once at the converged angle for further readouts. Each optimizer run builds its plan once. [Output selection](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/crates/quantsim_core/examples/vqe_energy_probe/plan.rs)

For repeated energy queries on a `PairedSiteState`, pass a slice of `LocalPauliTerm::One` and `LocalPauliTerm::Two` to `local_expectation_plan` once. Call `local_expectations(&plan)` on each new state with the same ordered wire pairs. The returned X, Y and Z expectations follow the supplied term order, so coefficients can be applied directly. Two-wire terms may act within a pair or across adjacent sites. For a directly prepared `ColumnMps`, use `LocalExpectationPlan::new(&layout, &terms)` and `plan.evaluate(&state)`. [VQE example](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/crates/quantsim_core/examples/vqe_energy_probe.rs)


`circuit.run_product_prefix(step_count)` provides the same readout interface for product states. It evolves built-in single-wire gates, SWAP, and eligible CX, CZ and CZPow operations using one pair of complex amplitudes per wire. In the [50-qubit QFT](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/crates/quantsim_core/circuits/qft_50.json), each controlled phase has a partner wire that is still a definite bit, so its exponent can be edited freely. A controlled gate that the backend cannot prove preserves separability returns its column and operation index. This can also happen after arbitrary rotations cancel back to a basis state.

`circuit.run_grouped_prefix(step_count)` keeps a state vector for each group of wires that must evolve together. A group can span nonadjacent wires. A group of `k` wires stores `2^k` complex amplitudes at 16 bytes each. Merges and splits also need temporary buffers. SWAP exchanges wire labels. After a multi-wire gate, the simulator checks the affected group for individual wires whose two conditional amplitude rows are proportional at stored precision. It stores those wires independently again. Rounding can leave a separable wire grouped. `state.group_wires(wire)` reports which physical wires are stored together.

For an individual complex amplitude, call `product.amplitude_wide(&index)`, `grouped.amplitude_wide(&index)`, or construct `let view = stabilizer.amplitude_view()` once and call `view.amplitude_wide(&index)` for each point. Use `quantsim_core::BasisIndex` for indices of any register width. The corresponding `amplitude(index)` methods accept a `u128` index. The product and grouped states retain the gate-defined phase. The stabilizer view fixes global phase by making the lowest occupied index positive real.

For exact stabilizer amplitudes at any width, call `view.exact_amplitude_wide(&index)` or `view.exact_amplitudes_wide(&indices)`. An out-of-register address returns `None`. A valid address returns either `ExactStabilizerAmplitude::Zero` or `Nonzero { phase_quarters, support_rank }`, representing `i^phase_quarters × 2^(−support_rank/2)`. For example, rank 10,239 and phase zero mean an amplitude of 2^(−5119.5) and a probability of 2^(−10239). Both remain specified exactly even when converting to floating point would yield zero.

Use `state.into_amplitude_view()` when the index will own the final state. On the dense path it reuses a tableau buffer for elimination. Use `state.amplitude_view()` to keep the tableau available. With the `quadratic-stabilizer-index` feature enabled, both constructors pack eligible near-full-rank dense states into affine support constraints, linear phases and a word-aligned triangle of pair coefficients. Sampling reconstructs translation masks from the constraints as temporary workspace. The web editor enables this feature. On native builds, eligible forward and backward elimination panels share one four-thread pool across index builds. Pivot selection stays sequential, and WebAssembly uses the sequential row kernel.

For native dense quadratic indexes, the builder uses blocked dot products starting at 8,192 wires for full support rank, or 4,096 wires when the rank deficit is one to eight. This saves backward elimination during construction. The index retains the forward rows and solves coordinates for supported amplitude queries. Once cumulative coordinate-solve time reaches the measured forward-elimination time, the next amplitude lookup converts the shared index to reduced pivot coordinates. That lookup pays the one-time backward pass and releases the forward rows. Sampling uses the same canonical support masks in either representation. The width thresholds come from the seed-controlled scrambled-circuit sweep on an Apple M1 Max.

### Matrix product state experiment on a 2×8 Sycamore patch

The native `sycamore_mps` example compares all 65,536 amplitudes with dense simulation after each round. Its guide gives replay commands and explains how to interpret fidelity and local readouts. [Sycamore experiment guide](https://github.com/benschneider/quantum_algorithm_simulator/blob/main/crates/quantsim_core/examples/sycamore_mps/README.md)

### Loading Built-in Templates

The current checkout includes a five-qubit plaquette with an explicit physical layout.

```rust
use quantsim_core::circuits;

let plaquette = circuits::load_template("plaquette_z_check").unwrap();
let layout = plaquette.layout.as_ref().unwrap();
assert_eq!(layout.positions.len(), 5);
assert_eq!(layout.links.len(), 4);
```

## Architecture

The library is organized into several key modules:

- **`circuit`**: Quantum circuit representation and manipulation
- **`engine`**: Simulation execution engine
- **`gates`**: Gate definitions and registry system
- **`types`**: Core data types and representations
- **`circuits`**: Built-in circuit templates

## Performance

- Parallel gate application using Rayon
- Efficient state vector representation
- Optimized for both small educational circuits and larger quantum algorithms

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/LICENSE-APACHE) or https://www.apache.org/licenses/LICENSE-2.0)
- MIT license ([LICENSE-MIT](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/LICENSE-MIT) or https://opensource.org/licenses/MIT)

at your option.

The ruthenium matrices and circuit prefixes are derived from molecular integrals published by Vera von Burg and colleagues under CC BY 4.0. [Original dataset and authors](https://doi.org/10.5281/zenodo.4769113) · [Data license](https://creativecommons.org/licenses/by/4.0/)
