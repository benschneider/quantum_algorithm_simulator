# Quantum Algorithm Simulator releases

## Main checkpoint · 10 December 2026

The amplitude solver can exploit fixed populations, cancel inverse gates and reuse contractions across local gate edits. The Inspector can read more entanglement cuts directly from retained states. [Solver checkpoint and remaining gaps](docs/solver-checkpoint.md)

## 0.4.6

- Build editable circuits from student-placed atoms, select the molecular active space and inspect spin sectors. New lessons cover Steane error correction, lattice surgery, period finding and reversible truth tables.
- Float and zoom the 3D Inspector, follow interacting wires and inspect skipped readouts. Full Run and the walkthrough use the planner’s workspace estimate. Eligible wide circuits calculate amplitudes as the student scrolls.
- The calibrated 53-qubit Sycamore template includes reference-checked amplitude and wire-probability experiments. The benchmark records exact readouts and approximate sampling separately. [Sycamore results](https://github.com/benschneider/quantum_algorithm_simulator/blob/699a6fb78ee39ffbc8fe538e5e4c6b184b49bbb3/docs/benchmarks/sycamore-sampling/README.md)
- Batched tensor contractions can skip output addresses that violate a proven parity check. On a 128-qubit shuffled circuit this reduced a mixed 16-address lookup from 591 to 380 ms. [Measurements and controls](https://github.com/benschneider/quantum_algorithm_simulator/blob/699a6fb78ee39ffbc8fe538e5e4c6b184b49bbb3/docs/benchmarks/cyclotomic/phase-counting.md#native-batched-amplitude-lookup)

## 0.4.5

- **Trace a water bond stretch through the gates.** Drag one hydrogen, inspect the active-space Hamiltonian, and plot energy and force. Open a scan point in the circuit editor, change a rotation, and compare its energy with the solved value at the same geometry. The lesson runs locally on desktop and web. [Model and reference checks](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/chemistry-readout/WATER_VIEW.md)
- **Navigate large circuits.** The grid scrolls independently of the gate palette and keeps wire names and step numbers visible. Run fills unlabelled ranges with editable sections. Saved labels survive reruns and JSON export. Rust callers constructing a `CircuitSection` literal should add `automatic: false` for an authored section.
- **Reuse repeated readouts.** MPS batches share partial contractions from either end of the wire ordering. Reusable Pauli plans support repeated energy and gradient evaluations as parameters change.

- Built-in gates use 88-byte operation slots on the tested 64-bit target, down from 160 bytes. At 6.55 million qubits this reduced authored memory from 3.653 GB to 2.105 GB. Under the same 5 GB limit, the signed branching tree completed with 17,379,999 source bits across all three masks in both wire orders. [Allocation profile, capacity sweep and matrix-heavy controls](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/entropy-budget/authored-storage.md)
- **Rust API migration.** The public `Operation.matrix` field now takes `Option<Box<GateMatrix>>`. Use `Some(Box::new(matrix))` when assigning an override and `as_deref()` when borrowing it. Existing circuit JSON loads as before. Explicit overrides require one additional allocation per matrix.
- Eligible signed stars and branching trees split into small conditional factors for exact readout. Alternating chains can use a two-weight amplitude lookup while preserving the MPS sampler’s seeded shot sequence. [Tree readout](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/entropy-budget/tree-readout.md) · [Alternating-chain results](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/entropy-budget/alternating-readout.md)
- Native grouped evolution and editor readout use the measured crossover for long-range rotation and CX circuits. [Matched dense and grouped timings](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/dense-crossover/README.md)

## 0.4.4

- Custom-gate JSON supports sparse rows alongside the editable row and saved column-major layouts. Sparse export reduced the 4,096-row benchmark circuit to 498,291 bytes and preserved all 8,192 output amplitudes. [File size, decode time and peak memory](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sparse-custom-gates/README.md#sparse-json-on-the-same-4096--4096-gate)
- Dense one- and multi-qubit gate updates preserve small finite amplitudes through intermediate steps and final readout.
- Dense simulation has specialized updates for CX, CZ and diagonal rotations. The editor indexes eligible sections of T, S, Z, T† and CX gates for amplitude lookup and hands the state to dense simulation at the first H after the section.
- Wide Clifford circuits use packed tableau evolution and amplitude lookup. The core exposes exact support and phase even when the amplitude would underflow in floating point. The editor consumes the final tableau when building its readout.
- The editor automatically selects paired-site matrix product states for eligible chains of Bell pairs. Complete forward QFT blocks in dense simulation use an FFT when snapshots are off. Partial blocks and per-step snapshots retain gate-by-gate execution.
- Wide stabilizer index construction uses adaptive elimination panels and skips inactive X words in the backward pass. On the 20,480-qubit scrambled circuit, compacting forward product tables made construction 12.3% slower than the production kernel in a matched native release benchmark. The web bundle includes the production kernel. [Timings and correctness checks](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/README.md#compact-forward-product-tables-2026-11-28)

- The compact selector analyzes the requested prefix. It can choose uncapped paired-site MPS using bond and storage estimates for local interactions. Native VQE examples reuse contraction plans and support adjoint gradients. [Selection rules](docs/solver-selection.md)
- MPS amplitude lookup rejects unsupported Bell-pair addresses early and reuses contraction buffers. The VQE adjoint reuses gradient buffers, builds only the retained Q columns, and selects the next QR pivot as each reflected column is completed. [64-qubit benchmark](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/README.md#selecting-the-next-pivot-during-the-householder-update-2026-12-01)
- The core library, editor and desktop package share version 0.4.4.

## 0.4.3

The software citation and Bell-pair walkthrough release archived the experiment at commit `7995ab2`. The Rust packages for that snapshot were version 0.4.2. [GitHub release](https://github.com/benschneider/quantum_algorithm_simulator/releases/tag/v0.4.3) · [Archived experiment DOI](https://doi.org/10.5281/zenodo.24518850)

## 0.4.2

**Results → Entanglement cut** lets you split a circuit into two groups of qubits and step through the gates that connect them. The inspector shows the rank and entropy bounds predicted from the gates. Through 16 qubits, it also calculates the numerical rank and entropy from the simulated state. [Open the simulator](https://benschneider.github.io/quantum_algorithm_simulator/)

- **Try the Bell pair.** Load **File → Load Template → Entanglement → bell** and press **Run**. Across the cut between q0 and q1, the rank is 2 and the entropy is 1 bit. Remove the H gate and run again. The CNOT still gives a rank bound of 2, while the measured rank falls to 1 and the entropy to zero. [Illustrated introduction](README.md#your-first-experiment)
- **Follow the Sycamore patch.** Under **Qubit layouts**, open **Sycamore 2×8 patch** and compare rounds 7 and 11 across the middle cut. The rank stays at 256 while the entropy falls from 7.632 to 7.199 bits. The circuit grid outlines the gates crossing the cut at the selected step. [Walkthrough and round-by-round results](crates/quantsim_ui/assets/docs/tutorials/template_guide.md#measure-entanglement-across-a-cut)
- **Read the qubit counts.** The revised benchmark introduction starts with the eight possible outcomes of a three-qubit measurement, then shows how a much wider circuit can still fit in memory. [What the qubit counts mean](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/README.md#what-the-qubit-counts-mean)

## 0.4.1

**File → Load Template** now groups 24 editable circuits into six categories. Under **Qubit layouts**, two new examples open directly in the 2D map. [Open the simulator](https://benschneider.github.io/quantum_algorithm_simulator/)

- **Ring interferometer (8 qubits).** At step 7, q4 and q5 each have a 50% chance of carrying the excitation. The Z gate at step 8 changes one path’s phase. When the paths recombine at step 11, q4 reads 1 every time. In **Circuit**, right-click that Z to remove it and press **Run**. The excitation now exits at q5. [Ring and tree walkthrough](crates/quantsim_ui/assets/docs/tutorials/template_guide.md#follow-a-ring-or-a-tree)
- **Binary tree GHZ (7 qubits).** Step through the CNOTs to watch the correlation reach each branch. At step 5 the only joint outcomes are seven zeros and seven ones, each with 50% probability.
- **Circuit scrolling.** The horizontal scrollbar stays visible whenever the timeline extends past the viewport. Click near its right end to reach the final columns of a wide timeline such as **Fourier transforms → qft 50**.

## 0.4.0

Install the desktop app from the `v0.4.0` Git tag. When this tag was cut, crates.io listed 0.2.2 for all three crates. [Desktop install command](crates/quantsim/README.md#quick-start)

- **Wide circuits.** The editor uses compact representations above 21 wires. **Est. peak RAM** estimates the simulation buffers before a run. Users can set their own warning threshold and run above it. [Wide circuits and RAM estimates](README.md#wide-circuits-and-ram-estimates)
- **Results.** Select **Overview** to see probability across the whole register, or **Amplitude waveform** to inspect phase over a range of indices. On wide circuits the overview counts all 1,024 shots. The per-wire probabilities come directly from the simulated state. [Results guide](README.md#results-view)
- **MPS ladder.** The browser lets you compare recorded bond caps for the 256-qubit benchmark. Desktop users can run the same eight-round echo locally. [Bond caps, return probabilities and memory](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/README.md#choosing-a-bond-cap)
- **Dense readout.** The exported 16-round Sycamore patch now reaches step 32 in the editor. Its final readout accepts the small norm drift accumulated by single-precision gates. [16-round circuit JSON](crates/quantsim_core/examples/sycamore_mps/patch.json)

### Templates for testing circuit width

**File → Load Template** includes **MPS ladder echo 256**, **phase echo 512** and **grouped blocks 1024**. The first opens the benchmark alongside the current circuit. The other two are editable. Remove one inverse rotation in the 512-wire example to change a single readout. Remove the bridge in the 1,024-wire example to change a pair’s correlation while each wire still reads 1 half the time. [Try the wide circuits](crates/quantsim_ui/assets/docs/tutorials/template_guide.md#try-a-wider-circuit)

## 0.3.0

Since 0.2.2, the simulator has gained two ways to explore the circuit you build on the gate grid. **2D layout** shows where the qubits sit and which sites are linked. **3D stack** places successive timesteps above that map. Rotate the stack and click a site to see the gate on that wire and its readout at that instant. [Open the simulator](https://benschneider.github.io/quantum_algorithm_simulator/)

### Follow a parity check through time

Open **File → Load Template → plaquette z check**. Four data qubits surround an ancilla, A0 (wire q4). The circuit flips q3 in step 1. Predict when A0 will first read 1.

1. In **2D layout**, click the central square, A0, to highlight the four neighbors it checks.
2. Switch to **3D stack**. Click A0 on layer 4, then layer 5. Its chance of reading 1 goes from 0% to 100% when the final CNOT couples q3 to q4. Dashed lines on the selected layer show physical links. Gold marks show the active gates.

| The five physical sites | The same sites through time |
| --- | --- |
| [![Four data sites around the central ancilla A0 in the 2D layout](docs/releases/0.3.0/plaquette-layout.png)](docs/releases/0.3.0/plaquette-layout.png) | [![Successive layers of the plaquette circuit with its central ancilla selected in the 3D stack](docs/releases/0.3.0/plaquette-stack.png)](docs/releases/0.3.0/plaquette-stack.png) |
| **Step 4.** A0 has checked q0, q1 and q2. Its chance of reading 1 is still 0%. | **Step 5.** The gold connection reaches q3. A0 now reads 1 with 100% probability. |

For your own circuit, choose **Edit layout** to start from a line, grid or ring, or enter your own coordinates and links. You can label wires as data or ancilla and give ranges of steps names such as *Encode data*. Layouts, roles and section names travel with the circuit JSON.

### Same syndrome, different outcome

Try **error correction bit flip**, then **error correction bit flip two faults**. Each template encodes one logical qubit across three data wires and uses two ancillas to record pairwise disagreements. A fault on the middle wire and faults on both outer wires produce the same ancilla readout, `11`, at step 7. The circuit therefore applies the same correction in both runs. Click **Decode output** to inspect q1 at step 13.

| One fault on q1 | Two faults on q0 and q2 |
| --- | --- |
| [![Decoded q1 has a 25% chance of reading 1 after one bit flip](docs/releases/0.3.0/bit-flip-single.png)](docs/releases/0.3.0/bit-flip-single.png) | [![Decoded q1 has a 75% chance of reading 1 after two bit flips](docs/releases/0.3.0/bit-flip-double.png)](docs/releases/0.3.0/bit-flip-double.png) |
| The correction restores the input. q1 reads 1 with 25% probability. | A logical flip remains. q1 reads 1 with 75% probability. |

The **error correction phase flip** pair lets you run the same comparison for phase faults. Inspect the two ancillas after **X coupling** at step 10, then q1 after **Decode output** at step 17.

### Faster simulation with less memory

Applying a multi-qubit gate to part of a larger circuit now updates small groups of amplitudes in place. The engine also hands the finished state to the results panel and reuses its probabilities when sampling shots.

| Native release benchmark on Apple Silicon | Before this change | 0.3.0 |
| --- | ---: | ---: |
| Time for four prepared gates on a dense 20-qubit state (CX, CZ, CCNOT and CXPow) | 110.85 ms | 86.29 ms |
| Peak live heap during a 20-qubit run with four Hadamards, without shots or snapshots | 20.0 MiB | 12.0 MiB |

The timings are medians of 16 samples per build after warm-up. The heap figures count live allocations during the run. With 1,024 seeded shots the same circuit also allocated 12 MiB less in total. The tested runs produced matching amplitudes, probabilities and seeded measurements. These figures compare native builds on the same machine. Browser timings will depend on the device.

### Circuit editing, tutorials and web delivery

- Load a second JSON circuit or template directly. Switching to a shorter circuit resets the selected step. An invalid replacement leaves the last working circuit and results available.
- Identify control and target wires on directional gates and swap their order. Placed custom gates retain their matrices, and controlled gates expose their editable parameters when reopened.
- Inspect the probability for each wire and the complex amplitudes of the joint state after any step. Probability charts keep the same 0–100% scale across runs and fit the horizontal axis when the displayed basis states change. The tutorial and results stack on smaller screens.
- Start the revised tutorial with a Bell pair, then follow the template guide through search, interference, teleportation or error correction. The Rust API examples and crate README snippets have also been updated and tested.
- Each push to `main` builds the WebAssembly simulator. The generated page, JavaScript and WebAssembly use matching asset hashes so a reload picks up the corresponding build.
