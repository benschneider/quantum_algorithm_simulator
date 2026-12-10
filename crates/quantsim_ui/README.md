# quantsim_ui

[![License](https://img.shields.io/badge/license-MIT%2FApache--2.0-informational?style=flat-square)](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/COPYRIGHT.md)
[![Rust](https://img.shields.io/badge/Rust-stable-orange?logo=rust)](https://github.com/benschneider/quantum_algorithm_simulator/blob/main/crates/quantsim_ui/rust-toolchain)
[![WASM](https://img.shields.io/badge/Target-WASM-563d7c?logo=webassembly&logoColor=white)]

A quantum circuit editor built with `egui` for the desktop and WebAssembly. Build gates on the timeline, inspect their physical positions in **2D layout**, or follow a wire through successive timesteps in **3D stack**.

## Build a molecule

Open **Experiments → Build a molecule**. Start with H₂, or place atoms on the
canvas and adjust their positions and the molecular charge. Select an active
space and an electronic spin sector. Choose **Generate
Hamiltonian** to inspect the energy contributions, orbital matrix, and Pauli
coefficients or the determinant Hamiltonian, depending on the active space.
**Edit in Circuit tab** opens the generated preparation after
you confirm. Start at step zero, edit a gate, or compare each step's energy
with the solved energy under **Chemistry** in the circuit **Inspector**.

The builder accepts elements H through Ne, planar positions in ångströms, and
up to 12 STO-3G atomic orbitals. Choose a charge that gives an even electron
count with at least one occupied and one empty orbital. By default, two electrons
can move between two orbitals. **Active space** shows how many circuit qubits
each choice uses. For example, neutral LiF with 12 active electrons in eight
orbitals has 784 electron configurations, which fit on 10 qubits. The selector
offers spaces with up to 22 active electrons and 12 orbitals when the dense
Hamiltonian fits the interactive limit of 1,296 configurations (up to 11
qubits). Nearly filled orbitals have fewer ways to arrange the electrons, so
adding electrons can also reduce the circuit width.

The builder reports the lowest energy in the selected spin sector,
along with the mean total spin squared. The water stretch lesson uses a
bond-oriented orbital pair so it can follow the same bond throughout a scan.

## Water stretch lesson

Open **Experiments → Water stretch** and drag the outlined hydrogen. **Generate
Hamiltonian** shows the physical energy terms, the orbital matrix, and the equivalent qubit
operators. **Solve bond scan** plots energy and force. Click a point to step
through its five preparation gates. The editor keeps your current circuit
until you confirm a replacement.

The lesson runs locally in Rust on desktop and web. See the
[model and validation notes](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/chemistry-readout/WATER_VIEW.md)
for the assumptions behind the curve.

## Max-Cut

Open **Experiments → Max-Cut**. Choose **Four vertices** to edit the edges,
or **Petersen · 10 vertices** to try a graph with 15 edges. Click vertices to
switch their group. For Petersen, 10 of the 1,024 assignments cut 12 edges,
the exact maximum. Compare the uniform random baseline with the expected cut
and chance of a maximum as you adjust the two QAOA angles. **Edit in Circuit
tab** opens that same one-layer circuit for stepping and editing.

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

### Prerequisites

- Rust stable and the `wasm32-unknown-unknown` target for the web build, as specified in the [UI toolchain](https://github.com/benschneider/quantum_algorithm_simulator/blob/main/crates/quantsim_ui/rust-toolchain)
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

To update the GitHub Pages build, run `./deploy-web.sh` from the repository root with Trunk 0.21.14, Python 3 and the WebAssembly target installed. When Pages serves `main /docs`, commit the regenerated `docs/` assets with the source. When Pages uses the GitHub Actions source, a push to `main` builds and deploys the site. [Deployment workflow](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/.github/workflows/pages.yml)

## Usage

### Keyboard and screen-reader controls

On the web, choose **Keyboard editor** or press **Alt+Shift+E** from the canvas. The dialog edits the same circuit as the grid. Choose a gate, enter its wires in gate order (starting at 0), and enter the placement step (starting at 1). For a Bell circuit on two empty wires, place H on wire 0 at step 1, then CX on wires `0,1` at step 2.

**Previous step**, **Read current step**, **Next step**, and **Run full circuit** announce the selected wire’s probability of measuring one and the solver that produced it. Use **Import circuit JSON** to replace the circuit with a wider example. Dense circuits up to five wires also report the nonzero joint probabilities, written with wire 0 on the right. **Escape** returns focus to **Keyboard editor**. Three-dimensional layouts and waveform graphics remain available on the canvas.

The RAM menu and the keyboard editor share an optional grouped amplitude-buffer limit in MiB. A blank keyboard limit uses the solver default. Zero allows readouts that need no dense grouped buffers. If a grouped gate would exceed the limit, the editor reports the gate and required space. Whole-process memory also includes the circuit, other solvers and readout buffers.

The [solver and editor checks](../../.github/workflows/solver-contracts.yml) run the browser regression with Node 22 and a fresh local Chromium profile. Serve the built site on loopback, start Chromium with `--remote-debugging-port=9222` and a temporary `--user-data-dir`, then run the following from this crate. The test opens its own tab and checks keyboard-produced Bell probabilities, wide solver transitions, budget errors, and their availability in the accessibility tree.

```sh
node tests/browser/keyboard.mjs http://127.0.0.1:8000/ http://127.0.0.1:9222
```

### Interface Overview

The application consists of several key panels:

- **Gates** expands directly below the timeline in the **Circuit** tab. Choose a gate by category, then click a cell to place it.
- **Circuit grid** scrolls across steps and down wires independently of the gate palette. Wire labels and timestep numbers stay visible as you scroll. Small circuits use only the space they need.
- **Qubit layout** sits below the grid. Choose **Edit layout** to arrange wires in a line, grid, ring or custom set of sites and links.
- **Results** shows each wire’s probability of reading 1 after the selected step. Choose **Amplitude waveform** to inspect individual amplitudes or **Overview** to see how probability is distributed across the register.
- **Top Panel**: Application controls and menu

### Basic Workflow

1. **Select Gates**: Click gates in the palette to select them
2. **Build Circuit**: Click on the circuit grid to place gates
3. **Configure**: Set initial states and circuit parameters
4. **Simulate**: Click "Run ▶" to execute the simulation
5. Choose **3D stack** and click a site to select its wire and step in **Results**. Drag to rotate the stack. For a five-wire example, load **File → Load Template → Error correction → plaquette z check** and compare q4 at steps 4 and 5.

### Key Features

#### Circuit Construction

- Choose a gate from the palette and click an empty cell to place it. For a controlled-X gate, click the control and then the target in the same column.
- Choose **Insert QFT…** to insert an editable Fourier transform. Select its first wire, width and starting point. Later gates move to the right.
- Use **Layout → Edit layout** to set site positions and physical links. The circuit JSON stores one integer `[x, y]` position per wire and lists each link as a pair of wire indices. You can apply gates between unlinked sites too.
- **Run** groups adjacent matching gate columns into sections wherever the timeline has no authored label. Empty columns separate groups. Click a section to inspect its last step. Use **Sections** beside the timestep slider to edit a label or description. Saving it preserves your wording on future runs. In **JSON**, choose **Copy to Clipboard** to save a copy of the circuit or paste an edited version and choose **Apply Changes**.

#### Simulation

- Step-by-step execution with time scrubbing
- The editor supports a full statevector through 21 wires. On eligible phase circuits, **Joint state** and **Amplitude waveform** calculate amplitudes as you scroll. Wider circuits use compact solvers. **Joint samples** summarizes 1,024 shots and **Wire readout** gives the individual probabilities.
- **Est. simulation RAM** estimates the major buffers for Full Run using the planner’s chosen representation, including room for the new readout while the previous result is still live. **Warn above** sets a warning threshold. The browser, allocator and application also use memory.
- **Budgeted walkthrough** admits numerical work within the specified workspace per group. A **?** marks an unavailable readout. **Limit grouped buffers** caps simultaneous dense factor buffers during grouped evolution. A WebAssembly replay after an MPS trial has a 256 MiB grouped-buffer ceiling, which you can lower.

| Representation | What takes space |
|---|---|
| Product state | Two amplitudes per independent wire. |
| Grouped state | A dense factor stores one complex amplitude per assignment of its wires. Joining two factors can temporarily keep both inputs and the larger output. |
| Phase and permutation index | Two initial amplitudes per wire and a list of phase and reversible gates. Supported terminal Hadamards add a small table for the wires whose phases affect their interference. |
| Paired-site MPS | A chain of tensors and temporary matrices for updating them. The connections between neighboring tensors grow when they need to carry more independent correlations. |
| Stabilizer tableau | Packed bits describing Pauli operators and their signs, plus indexes for the requested readout. The Clifford-prefix route can store additional gate phases. |

The planner allows for a grouped fallback when state-dependent checks can change the route. This can put the estimate above the allocation seen in a particular run.

**What stays compact?** Try **fourier wave 50** for independent wires, **phase echo 512** for single-wire phases, or the **1,000-qubit Ising chain** for shallow nearest-neighbor interactions. A smaller **32-qubit butterfly scrambler** connects its two halves by step 10. The walkthrough then estimates 128 GiB for the dense fallback. **MPS ladder echo 256** opens a separate bond-cap experiment. [Template walkthroughs](https://github.com/benschneider/quantum_algorithm_simulator/blob/main/crates/quantsim_ui/assets/docs/tutorials/template_guide.md#try-a-wider-circuit)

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

- Apache License, Version 2.0 ([LICENSE-APACHE](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/LICENSE-APACHE) or https://www.apache.org/licenses/LICENSE-2.0)
- MIT license ([LICENSE-MIT](https://github.com/benschneider/quantum_algorithm_simulator/blob/735b481d5659d03b5f8a9a919480ac9a9cd60f43/LICENSE-MIT) or https://opensource.org/licenses/MIT)

at your option.

The ruthenium energy results are derived from molecular integrals published by Vera von Burg and colleagues under CC BY 4.0. [Original dataset and authors](https://doi.org/10.5281/zenodo.4769113) · [Data license](https://creativecommons.org/licenses/by/4.0/)
