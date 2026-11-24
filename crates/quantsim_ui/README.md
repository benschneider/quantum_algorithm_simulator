# quantsim_ui

[![License](https://img.shields.io/badge/license-MIT%2FApache--2.0-informational?style=flat-square)](https://github.com/benschneider/quantum_algorithm_simulator/blob/v0.4.0/COPYRIGHT.md)
[![Rust](https://img.shields.io/badge/Rust-1.87.0-orange?logo=rust)](https://github.com/benschneider/quantum_algorithm_simulator/blob/v0.4.0/crates/quantsim_ui/rust-toolchain)
[![WASM](https://img.shields.io/badge/Target-WASM-563d7c?logo=webassembly&logoColor=white)]

A quantum circuit editor built with `egui` for the desktop and WebAssembly. Build gates on the timeline, inspect their physical positions in **2D layout**, or follow a wire through successive timesteps in **3D stack**.

## Features

- **Visual Circuit Builder**: Drag-and-drop interface for constructing quantum circuits
- **Interactive Simulation**: Real-time quantum state visualization with time scrubbing
- **Bloch Sphere Visualization**: 3D visualization of single-qubit states
- **Built-in Tutorials**: Comprehensive in-app learning materials
- **JSON Import/Export**: Save and share circuits easily
- **Custom Gate Editor**: Define your own quantum gates
- **Template Library**: Pre-built circuits for common quantum algorithms
- **WebAssembly Support**: Runs directly in the browser

## Live Demo

Try the application online: https://benschneider.github.io/quantum_algorithm_simulator/

## Building and Running

To embed the editor in a Rust application, add `quantsim_ui = "0.4"` to your dependencies and import `quantsim_ui::QCSimApp`. To build the browser app from source, use the repository checkout below.

### Prerequisites

- Rust 1.87.0 and the `wasm32-unknown-unknown` target for the web build, as specified in the [UI toolchain](https://github.com/benschneider/quantum_algorithm_simulator/blob/v0.4.0/crates/quantsim_ui/rust-toolchain)
- Trunk (for WASM builds)

### Local Development

```bash
# Install trunk if not already installed
cargo install trunk

# Clone the repository
git clone https://github.com/benschneider/quantum_algorithm_simulator.git
cd quantum_algorithm_simulator/crates/quantsim_ui

# Serve locally
trunk serve
```

The application will be available at `http://localhost:8080`.

### Building for Production

```bash
trunk build --release
```

## Usage

### Interface Overview

The application consists of several key panels:

- **Gate Palette** (Left): Available quantum gates organized by category
- **Circuit Grid** (Center): Main canvas for building circuits
- **Qubit layout** sits below the grid. Choose **Edit layout** to arrange wires in a line, grid, ring or custom set of sites and links.
- **Results** shows each wire’s probability of reading 1 after the selected step. Choose **Amplitude waveform** to inspect individual amplitudes or **Overview** to see how probability is distributed across the register.
- **Top Panel**: Application controls and menu

### Basic Workflow

1. **Select Gates**: Click gates in the palette to select them
2. **Build Circuit**: Click on the circuit grid to place gates
3. **Configure**: Set initial states and circuit parameters
4. **Simulate**: Click "Run ▶" to execute the simulation
5. Choose **3D stack** and click a site to select its wire and step in **Results**. Drag to rotate the stack. For a five-wire example, load **File → Load Template → plaquette z check** and compare q4 at steps 4 and 5.

### Key Features

#### Circuit Construction
- Visual drag-and-drop gate placement
- Support for multi-qubit gates
- Real-time circuit validation

#### Simulation

- Step-by-step execution with time scrubbing
- Up to 21 wires, **Joint state** lists the populated basis states above the display threshold. For wider circuits, **Joint samples** summarizes 1,024 shots and **Wire readout** gives each wire’s probability directly from the simulated state.
- Open the estimated peak RAM beside **Run** to set **Warn above** in MiB. The estimate covers simulation buffers. A warning still lets you run the circuit.

**File → Load Template** includes two editable wide circuits, **phase echo 512** and **grouped blocks 1024**. **MPS ladder echo 256** opens a separate bond-cap experiment. Its browser view shows the recorded return curve, and its desktop **Run echo** button executes the selected cap. [Wide circuit walkthroughs](https://github.com/benschneider/quantum_algorithm_simulator/blob/v0.4.0/crates/quantsim_ui/assets/docs/tutorials/template_guide.md#try-a-wider-circuit)

#### Learning Tools
- Interactive tutorials covering quantum concepts
- Gate reference with matrix representations
- Bloch sphere demonstrations

## Architecture

Built using the Model-View-Update (MVU) architectural pattern:

- **Model**: Centralized `AppState` managing all application data
- **View**: Composable UI components built with `egui`
- **Update**: Message-driven state updates through dedicated handlers

## Dependencies

- `quantsim_core`: Core simulation engine
- `egui`: Immediate mode GUI framework
- `eframe`: WebAssembly application framework
- `serde`: Serialization for circuit persistence

## Contributing

See the main repository for contribution guidelines.

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](https://github.com/benschneider/quantum_algorithm_simulator/blob/v0.4.0/LICENSE-APACHE) or https://www.apache.org/licenses/LICENSE-2.0)
- MIT license ([LICENSE-MIT](https://github.com/benschneider/quantum_algorithm_simulator/blob/v0.4.0/LICENSE-MIT) or https://opensource.org/licenses/MIT)

at your option.
