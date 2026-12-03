# Quantsim 0.4.5 local simulator comparison

December 3, 2026. Quantsim tag `v0.4.5`, commit `8903fb8`, on an Apple M1 Max with 32 GB. Each cell gives **median compute milliseconds / whole-process peak RSS in MiB**. Each trial used a fresh process. The worker order rotates or alternates. Timers start with the backend circuit constructed and include evolution and the specified readout. The recorded process times also include launch, imports, input construction, and output. Python runtime memory is included in RSS. Rayon, OpenMP, Accelerate and OpenBLAS thread counts were set to one and Aer was limited to one thread.

## Scrambled Cliffords and Ising

Five trials per simulator and circuit. The seeded Clifford circuits contain 24 rounds of H/S and shuffled CX pairs. Each backend returns eight single-wire Z expectations. An additional untimed signed Pauli witness checks a nonzero observable at each width. The 24-qubit Ising circuit is the repository's reduction of the 34-qubit QASMBench fixture. Each backend returns the same 256 complex amplitudes. Rotation angles were rounded to the same binary32 inputs and the timing includes each simulator's public state or job initialization. [Clifford generator](../random-clifford/generate.py) · [Ising source](../ising-24.qasm) · [Raw trials](clifford-ising.csv)

| Workload | Quantsim | Stim | MQT DDSIM | Aer MPS | Qulacs |
|---|---:|---:|---:|---:|---:|
| Clifford, 2,048 qubits, 73,728 gates | 3.389 / 11.6 | 5.244 / 5.8 | — | — | — |
| Clifford, 10,240 qubits, 368,640 gates | 112.558 / 89.4 | 153.397 / 66.2 | — | — | — |
| Clifford, 30,000 qubits, 1,080,000 gates | 891.913 / 534.5 | 1,078.890 / 481.2 | — | — | — |
| Ising, 24 qubits, 258 gates | 0.212 / 2.6 | — | 1.356 / 79.1 | 4.490 / 76.2 | 3,193.332 / 271.4 |

The two native Clifford workers matched all local expectations and the signed witnesses of weights 1,397, 7,681 and 21,609. In increasing width order their expected signs were −1, −1 and +1. Across the Ising runs the largest absolute complex-amplitude error against the analytic reference was 1.12 × 10⁻¹⁴. Quantsim selected paired-site MPS on Ising. [Witness generator](../random-clifford-witness.py)

## Long-range rotations and CX

Five trials per cell. One seeded circuit at each width, eight rounds, 256 indexed complex amplitudes and three single-wire probabilities. All engines used identical angles rounded to binary32. The Quantsim dense core returns a full single-precision state and probability vector internally. The compact core selected double-precision grouped evolution at 22 qubits. The 21-qubit grouped and both dense rows request their routes explicitly. This benchmark invokes the core API. Editor rendering, histogram preparation and waveform output are outside this readout. [Fixture and readout worker](../dense-crossover/worker.rs) · [Raw trials](long-range.csv)

| Workload | Quantsim dense | Quantsim grouped | Quantsim compact auto | Qulacs | Aer statevector |
|---|---:|---:|---:|---:|---:|
| 21 qubits, 248 gates | 489.758 / 26.8 | 810.651 / 34.9 | — | 609.347 / 47.3 | 650.741 / 107.9 |
| 22 qubits, 264 gates | 1,028.654 / 50.8 | — | 1,904.100 / 83.1 | 1,312.113 / 79.3 | 1,394.869 / 140.3 |

Across both widths the largest probed complex-amplitude difference against Qulacs complex128 was 9.08 × 10⁻¹⁰. The corresponding maximum single-wire probability difference was 8.43 × 10⁻⁸. The comparison uses each trial's unaligned complex results. Earlier full-vector tests found that switching grouped evolution to single precision can alter individual seeded shots. [Prior precision and sampling controls](../dense-crossover/README.md#dense-and-grouped-with-the-same-editor-readout)

## Signed binary trees in both wire orders

Three trials per completed cell. Each worker evolves the same signed tree, answers the same 64 complex-amplitude queries and samples 256 full-register shots. Signs and edge phases are fixed per width, and shuffled order changes only the wire labels. Each external backend samples with seed 42. The native timer sums evolution, amplitude lookup and sampling. Aer runs one job including the saves and measurements. DDSIM simulates the shots and indexes the resulting decision diagram. The external workers compare complex amplitudes and verify all forced target bits on their returned shots after timing. The independent tree oracle checks Quantsim's exact seeded sequence. [Tree worker](../entropy-budget/src/bin/tree_readout.rs) · [Independent oracle](../entropy-budget/src/bin/tree_verify.rs) · [Raw trials and masks](tree.csv)

| Workload | Quantsim | MQT DDSIM | Aer MPS |
|---|---:|---:|---:|
| 16 qubits, 45 gates, natural | 3.800 / 4.6 | 2.461 / 78.9 | 13.841 / 76.1 |
| 16 qubits, 45 gates, shuffled | 3.184 / 4.6 | 2.389 / 79.1 | 12.810 / 76.0 |
| 56 qubits, 162 gates, natural | 0.234 / 2.4 | 30 s wall limit / 2,091.3 | 69.179 / 77.1 |
| 56 qubits, 162 gates, shuffled | 0.239 / 2.5 | 30 s wall limit / 1,701.1 | 408.326 / 80.8 |

At 56 qubits all 64 Quantsim amplitudes matched the independent reference exactly in each order. At 16 qubits maximum occupied relative error was below 9.55 × 10⁻¹⁵. Each of the four Quantsim fixtures reproduced all 256 reference shots in order. External engines use their own random number generators. Across completed external trials the maximum absolute amplitude difference from the checked Quantsim output was 3.48 × 10⁻¹⁴. Each 56-qubit DDSIM run reached the 30-second wall limit before its first completed result. The stopped rows report observed RSS at termination, with no completed runtime. The second guard was 5 GB process RSS. These results describe the tested masks, layouts, backends, readouts, and CPU.

## Replay

Compared versions were Qulacs 0.6.14, Qiskit Aer 0.18.4, MQT DDSIM 2.7.0 and the local native Stim Clifford worker with SHA-256 `97b664d1d23b9a5c29bbdfd0fffe6fc2facb7d49b307e1fbf8e76bb10002bc13`. The package comparisons use the native Rust release profile and installed arm64 Python packages. The [replay archive](replay-inputs.tar.gz) contains the exact additional drivers, Ising operations and native worker used. Extract into a separate checkout of the tag. Set up the Python environments and the Stim executable as in the [original comparison harness](../random-clifford/run.py). The Python in `target/qedc-env` needs NumPy, psutil, Qiskit and Aer. DDSIM and Qulacs use the separate environments `target/mqt-ising` and `target/qulacs-venv`.

From the checkout root run the commands below. The comparison drivers write fresh CSV files into the output directory.

```sh
mkdir -p docs/benchmarks/comparison-0.4.5
tar -xzf /path/to/replay-inputs.tar.gz
target/qedc-env/bin/python docs/benchmarks/random-clifford/generate.py target/cliffwide 2048 10240 30000
cargo build --release --locked --manifest-path docs/benchmarks/random-clifford/Cargo.toml --target-dir target/audit
cargo build --release --locked --manifest-path target/qasmb-ising/Cargo.toml --target-dir target/audit --bin rebench
cargo build --release --locked --manifest-path target/compare-045/dense/Cargo.toml --target-dir target/audit
cargo build --release --locked --manifest-path docs/benchmarks/entropy-budget/Cargo.toml --target-dir target --bin tree_readout --bin tree_verify
python3 target/compare-045/compare.py
target/qedc-env/bin/python target/compare-045/tree.py
python3 target/compare-045/dense.py
```
