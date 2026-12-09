# Quantum Algorithm Simulator

[![Demo](https://img.shields.io/badge/demo-try%20now-2ea44f)](https://benschneider.github.io/quantum_algorithm_simulator/)
[![Zenodo DOI (all versions)](https://zenodo.org/badge/DOI/10.5281/zenodo.24518849.svg)](https://doi.org/10.5281/zenodo.24518849)
[![License](https://img.shields.io/badge/license-MIT%2FApache--2.0-informational?style=flat-square)](COPYRIGHT.md)
![Status](https://img.shields.io/badge/status-active-2ea44f)
![Rust](https://img.shields.io/badge/language-Rust-orange?logo=rust)
![WASM](https://img.shields.io/badge/Target-WASM-563d7c?logo=webassembly&logoColor=white)
[![Conventional Commits](https://img.shields.io/badge/Conventional%20Commits-1.0.0-fa6673?logo=conventionalcommits&logoColor=white)](https://www.conventionalcommits.org/en/v1.0.0/)

How can two qubits each have a 50% chance of reading 1, yet agree every time you measure them? You can try that experiment in two steps. This simulator runs in your browser and lets you inspect a circuit after each step. [Open the simulator](https://benschneider.github.io/quantum_algorithm_simulator/)

## See it in action

Watch the 3D Inspector step through a **53-qubit phase echo**. A gate on q33 leaves every wire’s measurement probabilities unchanged at step 9. By step 17, its effect is visible on q23.

<img src="docs/phase-echo-inspector.gif" width="960" alt="The highlighted layer rises through the 3D circuit as CNOT gates spread from q23 and reverse. With the Z gate on q33, q23 ends at 1 every time. Removing that gate makes q23 end at 0.">

Try it under **File → Load Template → Qubit layouts → sycamore echo 53**. Remove the Z on q33 and run it again. [Watch the echo in 2D (29 seconds)](https://benschneider.github.io/quantum_algorithm_simulator/showcase/sycamore-echo-53.mp4) · [Follow a single 1 across the chip (36 seconds)](https://benschneider.github.io/quantum_algorithm_simulator/showcase/sycamore-3d-walkthrough.mp4)

For the **2019 Sycamore random-sampling experiment**, choose **File → Load Template → Scale experiments → Sycamore random sampling (53 qubits)**. You can step through all 81 layers. At the default 1 MiB budget, all 53 wire probabilities are available through step 14, some through step 42, and unavailable values appear as **?**. [Verified walkthrough](docs/benchmarks/sycamore-sampling/editor-walkthrough.md) · [Checkpoints and experimental data](crates/quantsim_ui/assets/docs/tutorials/template_guide.md#try-the-2019-sycamore-sampling-experiment)

## Your first experiment

A **qubit** is a unit of quantum information. When you measure one here, you get a single bit, either 0 or 1. Its state before measurement tells you the chance of each answer. A **gate** is an operation that changes the state. A **circuit** is a sequence of gates.

Open **File → Load Template → Entanglement → bell**. Each horizontal row is one qubit, labeled q0 or q1. Read the numbered columns from left to right. Both qubits start at 0. [Watch the two-gate Bell walkthrough](docs/demo.gif)

<img src="docs/bell-circuit.png" width="420" alt="Two rows labeled q0 and q1. In step 1, H acts on q0. In step 2, q0 is the control and q1 is the target of the same gate.">

1. Click **1**. The **H** (Hadamard) gate puts q0 into a *superposition*. Measuring q0 now gives 0 or 1 with equal probability. Nothing has acted on q1 yet, so it still reads 0 every time.
2. Click **2**. **Ctrl** and **X tgt** are the two ends of one gate, called controlled-X (CX). It leaves q1 alone where q0 is 0 and flips q1 where q0 is 1. In **Results**, scroll to **Joint state**. What happened to the chance of seeing the two qubits disagree?

| When you measure | Possible results, written as q1 q0 |
| --- | --- |
| Before the gates | `00` every time |
| After H | `00` or `01`, each 50% |
| After CX | `00` or `11`, each 50% |

At the last step, either qubit on its own looks random. Read them together and they always match. The gates have prepared a **Bell pair**, an entangled state. You need a shared quantum state to fully describe the pair. To try a change, right-click the H gate to remove it and press **Run**. Can you explain why the only result is now `00`?

## Where phase shows up

Light waves traveling along two paths can reinforce or cancel each other when they meet. Quantum **amplitudes** can do the same. Each path contributes an amplitude with a size and a phase. The relative phase determines whether the contributions reinforce or cancel. Squaring the size of the combined amplitude gives the probability of that outcome.

Open **File → Load Template → Qubit layouts → Ring interferometer (8 qubits)**. At step 7 there is a single 1 to find. It is equally likely to be at q4 or q5. At step 8 a **Z** gate changes the phase on one path, and both probabilities still read 50%. Press **Run** to recombine the paths. The 1 arrives at q4 every time. Now switch to **Circuit**, right-click the Z on q4 at step 8, and run again. The 1 arrives at q5. That change of exit is how you can see the effect of phase.

## Results view

- **Wire readout** answers a question about one qubit. **P(1)** is its chance of giving 1 if you measure it at the selected step.
- **Joint state** answers a question about all the qubits together. Each string is one possible result, with q0 on the right. On wider circuits, **Joint samples** shows the results of 1,024 simulated measurements. Each measurement is called a *shot*.
- **Overview** shows how much probability falls in each range of bit strings. **Amplitude waveform** shows the real and imaginary parts of the amplitudes. Together these two traces let you see phase changes that leave the probabilities unchanged.

Click a numbered column to revisit a step, choose **Play** to advance every two seconds, or open **Layout → 3D stack** to see the steps stacked above one another. [See a circuit in the 3D results view](docs/plaquette-stack.jpg)

If a long row of wires is hard to follow, choose **Arrange by interactions** in the Circuit tab’s **Inspector** or in **Layout**.
For **bell 256**, this brings q0 and q255 together and puts the other 254 wires in a grid.
When parity checks share data qubits, the arrangement also uses which wires belong to each check. In **Steane**, for example, q6 belongs to all three Z checks.
Use step 0 to arrange for the whole circuit, or select a step first to give nearby gates more weight.
Preview the same positions in 2D or 3D, then choose **Save layout** or **Cancel**.
Saving moves the drawing and preserves the gate order, wire identities and physical links.

## Wide circuits and RAM estimates

If you measure all three qubits in a circuit, you get three bits. Eight different strings are possible, from `000` to `111`. Each extra qubit doubles the number of possible strings. The circuit determines which ones occur and how likely they are.

**Surprised that a wide circuit just ran on your laptop?** Sometimes a few rules describe all its possible outcomes. Quantsim can use those rules to answer the measurement you asked for.

Try **Scale experiments → bell 256** under **File → Load Template**. Only the first and last qubits form a Bell pair. The other 254 stay at zero. The simulator can store that pattern compactly. The shallow **1,000-qubit Ising chain** also has a small readout because each spin’s measurement depends on only a few neighbors. [Ising walkthrough](docs/benchmarks/qasmbench-ising-1000-walkthrough.md)

**Est. simulation RAM** beside **Run** follows the planner’s choice for the full circuit. It includes working storage and Results buffers. For example, a grouped state holds one amplitude table per interacting group, while a phase index stores instructions for calculating the amplitudes you view. A solver that may retry gets an allowance for that retry. The browser, interface and allocator also use memory. Open the menu to set a warning threshold or a walkthrough budget. [What the qubit counts mean, with measured examples](docs/benchmarks/README.md#what-the-qubit-counts-mean)

For a memory stress test, try the **32-qubit butterfly scrambler**. By step 10 the gates connect both halves, and the walkthrough estimates 128 GiB for its dense calculation. The 152-wire phase example below fits a 1 MiB walkthrough budget because its phases have a compact description. [Scrambler walkthrough](crates/quantsim_ui/assets/docs/tutorials/template_guide.md#find-the-first-unreadable-step-in-a-scrambler)

## How the simulator does the work

A general way to simulate a circuit is to keep one amplitude for every possible bit string. That works for any gate, but every extra qubit doubles the list. Quantsim checks the gates leading up to the step you selected to see whether a smaller description will work.

| Technique | Where you can see it | Why it helps |
|---|---|---|
| Independent groups | The **bell 256** template | Only two wires share the Bell pair. The other 254 can each be described on their own, so the simulator can avoid building one enormous list. |
| Stabilizer rules | Wide circuits made from gates such as H, S and CX | A short set of rules describes which measurements agree and how gates change the state. Updating those rules can track even strongly entangled qubits exactly. |
| On-demand amplitudes | A circuit that prepares a superposition and then changes phases | A phase gate can change an amplitude while leaving its probability alone. The editor can keep those phase changes and work out the amplitudes you scroll to or plot. A final Hadamard can turn the stored phases into a visible probability change. [152-wire example](docs/benchmarks/README.md#two-final-hadamards-on-152-wires) |
| Matrix product states (MPS) | Chains of interacting neighbors | The chain is stored in pieces. Each link carries the information shared across that cut. When a small link suffices at every cut, the whole state takes much less memory. |
| Local calculations and reuse | The 64-qubit energy benchmark below | To find one contribution to the energy, trace back which gates could affect it. Nearby contributions can share work, and a backward pass can find how the energy changes with many gate angles at once. |

Two experiments show how a problem becomes a circuit you can edit:

- **Build a molecule** uses an *active space*. You choose which orbitals (places electrons can occupy) can change their occupation. This keeps the calculation small enough to explore. The reported energy belongs to that choice of orbitals and spin. [Molecule builder](crates/quantsim_ui/README.md#build-a-molecule)
- **Max-Cut** gives each vertex one qubit. Its measured bit chooses a side, and each edge crossing between sides scores a point. One round of *QAOA* marks assignments with a phase based on their score, then mixes them. On the ten-vertex Petersen graph, the default angles raise the chance of a best cut from **0.98%** for a random assignment to **19.77%**. The demo checks all 1,024 assignments to establish the exact maximum. [Try the Max-Cut experiment](crates/quantsim_ui/README.md#max-cut)

## Benchmark evolution on a 64-qubit VQE circuit

A variational quantum eigensolver (VQE) adjusts a circuit parameter to lower its energy. In this native 64-qubit Ising benchmark, all four versions took 11 optimizer updates and reached the same energy to 12 significant digits (−27.5520769039).

| Energy readout | Gradient method | Preparations or evaluations | Full runtime |
|---|---|---:|---:|
| Evaluate 127 terms separately | Parameter shift | 4,622 | 172.22 s |
| Reuse contractions across terms | Parameter shift | 4,622 | 14.27 s |
| Reuse contractions across terms | Full-chain adjoint sweep | 14 | 0.932 s |
| Evaluate terms in exact seven-wire windows | Batched local adjoint | 14 local objective evaluations | **3.01 ms** |

The first change made each energy evaluation cheaper. The second removed 384 shifted circuit preparations per gradient. The shared planner in the VQE example selects local windows for this objective. The first three timings are medians of two release runs per method, and the window timing is the median of nine. [Parameter-shift runs](docs/benchmarks/vqe-optimization.csv) · [Adjoint runs](docs/benchmarks/vqe-adjoint.csv) · [Matched objective comparison](docs/benchmarks/README.md#matched-vqe-rerun-with-automatic-selection-2026-11-29) · [Solver ranges and other benchmarks](docs/benchmarks/solver-selection.md)

We also ran the same Clifford circuits in Quantsim and Stim to see where Quantsim spent time and memory and to check its results. The two simulators agreed on all 95,541 single-wire Z-basis probabilities we checked. [Stim project](https://github.com/quantumlib/stim) · [Comparison and correctness checks](docs/benchmarks/README.md#matched-evolution-replay-after-panel-tuning-2026-11-28)

## Explore further

- **Try another experiment.** Open **Help → Tutorial** for guided exercises. The template guide covers Fourier waves, teleportation, and error correction, with steps to inspect and changes to try. [Template guide](crates/quantsim_ui/assets/docs/tutorials/template_guide.md)
- **Build your own.** Select a gate from **Gates**, then click an empty cell in **Circuit**. For a CX, click the control wire first and the target wire second in the same column. In the browser, **Alt+Shift+E** opens the keyboard editor for gate placement, stepping, and reading probabilities. The **JSON** tab lets you copy a circuit or paste one to share. [Keyboard controls](crates/quantsim_ui/README.md#keyboard-and-screen-reader-controls) · [Editor guide](crates/quantsim_ui/README.md#usage)
- **Measure entanglement.** In **Results → Entanglement cut**, split the wires into two groups to see how strongly the groups are entangled. Try the Bell pair first, then follow the same measurement on the 16-qubit Sycamore patch. [Cut inspector walkthrough and results](crates/quantsim_ui/assets/docs/tutorials/template_guide.md#measure-entanglement-across-a-cut)
- **Run locally or use Rust.** The desktop app runs offline. Developers can also use the simulation library directly. [Desktop installation](crates/quantsim/README.md#quick-start) · [Rust library](crates/quantsim_core/README.md) · [Web build](crates/quantsim_ui/README.md#building-for-production) · [Release notes](RELEASES.md)

## Citation

If you use this simulator in research, cite the version you ran. On GitHub, select
**Cite this repository** to copy the citation. [Citation metadata](CITATION.cff)

The archived source for **v0.4.3** has its own DOI: [10.5281/zenodo.24518850](https://doi.org/10.5281/zenodo.24518850).

For benchmark results, report the backend and requested readout. The editor’s automatic MPS route uses floating-point arithmetic and can replay the circuit with grouped statevectors if its storage budget is exceeded. The separate ladder experiment allows a deliberate bond cap. Report that cap alongside its measured echo return.

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE) or https://www.apache.org/licenses/LICENSE-2.0)
- MIT license ([LICENSE-MIT](LICENSE-MIT) or https://opensource.org/licenses/MIT)

at your option.

### Contribution

Unless you explicitly state otherwise, any contribution intentionally submitted
for inclusion in the work by you, as defined in the Apache-2.0 license, shall be
dual licensed as above, without any additional terms or conditions.

## Publishing the Rust crates

The `cargo-publish` branch prepares the crates.io packages. To publish an update, create a short-lived token with **publish updates** permission for `quantsim_core`, `quantsim_ui` and `quantsim`. Enter it at the local `cargo login --registry crates-io` prompt. [crates.io token settings](https://crates.io/settings/tokens)

From the repository root, publish in dependency order. Wait for each version to appear in the registry before continuing.

```sh
cargo publish --locked --registry crates-io --manifest-path crates/quantsim_core/Cargo.toml
cargo publish --locked --registry crates-io --manifest-path crates/quantsim_ui/Cargo.toml
cargo publish --locked --registry crates-io --manifest-path crates/quantsim/Cargo.toml
```

Add `--dry-run` to check a package without uploading it. A public-registry dry run of the UI or desktop package needs its new dependencies to be available first. [Cargo publish](https://doc.rust-lang.org/cargo/commands/cargo-publish.html)
