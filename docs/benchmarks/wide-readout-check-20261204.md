# Circuit readouts on the December 4 checkout

Quantsim core commit `088a65e890768dec44d76979e5a8734ab8a7ab34`, Apple M1 Max, 32 GB, macOS 27.2.1, Rust 1.99.1. Values are medians of three fresh processes per cell. Each worker had one thread requested through OpenMP, OpenBLAS, Accelerate and Rayon. Peak memory is the whole child process's maximum resident set, measured with Darwin `wait4`. Process time includes launch, input construction, library imports and output. Compute time starts with the backend circuit constructed and includes evolution and the requested readouts. The Python workers' process peaks include the Python runtime.

## Wide Clifford and local-phase circuits

| Circuit | Qubits | Backend | Compute (ms) | Process (ms) | Peak RSS (MiB) | Maximum absolute expectation error |
|---|---:|---|---:|---:|---:|---:|
| Scrambled Clifford | 2,048 | Quantsim automatic tableau | 3.567 | 11.927 | 11.52 | 0 |
| Scrambled Clifford | 2,048 | Stim native | 5.474 | 19.758 | 5.80 | 0 |
| Scrambled Clifford | 10,240 | Quantsim automatic tableau | 101.404 | 132.113 | 89.70 | 0 |
| Scrambled Clifford | 10,240 | Stim native | 137.399 | 195.939 | 66.22 | 0 |
| Local non-Clifford phase chain | 2,048 | Quantsim automatic paired-site MPS | 2.641 | 6.145 | 3.98 | 1.57 × 10⁻⁸ |
| Local non-Clifford phase chain | 2,048 | Aer MPS | 94.280 | 394.408 | 94.56 | 1.12 × 10⁻¹³ |
| Local non-Clifford phase chain | 10,240 | Quantsim automatic paired-site MPS | 12.967 | 19.629 | 9.16 | 1.67 × 10⁻⁸ |
| Local non-Clifford phase chain | 10,240 | Aer MPS | 465.476 | 822.786 | 162.11 | 6.65 × 10⁻¹³ |

The seed-53 Clifford fixture applies 24 H/S and shuffled CX rounds, totaling 73,728 and 368,640 gates at the two widths. Both simulators matched all eight single-wire Z expectations from independent backward Pauli propagation, each exactly zero. A separate circuit measured a forward-propagated signed Pauli. Both engines returned −1 for support weights 1,397 and 7,681. The local-phase chain has one H or Ry and one Rz per wire, then a controlled phase on each neighboring pair (6,143 and 30,719 gates, seeds 20263177 and 20271369). Its maximum measured MPS bond was two. An analytic contraction gave reference X values of (0.7923425071, 0.8471716399, 0.8359038654) and (0.7646951416, 0.4662624322, 0.9132904588) for the two endpoints and center, in left-to-right order. Every angle is a small integer multiple of 1/256. Rounding all 6,144 and 30,720 input scalars to binary32 changed zero values and left all six oracle values identical. The observed Quantsim residuals therefore persist with exactly matched angles. Aer used MPS with zero truncation threshold. Trial order alternated Quantsim-first, comparator-first, Quantsim-first. [Raw trials](wide-readout-check-20261204.csv) · [Clifford fixture and oracle](random-clifford/generate.py) · [Signed observable](random-clifford-witness.py) · [Local-phase fixture and oracle](random-local-wide.py)

## Long-range non-Clifford circuit

The 22-qubit circuit applies eight rounds of Rx/Ry rotations alternating with shuffled long-range CX pairs. Its 264 gates include 88 CXs spanning 5–20 wire positions across 70 distinct pairs. Quantsim's automatic compact route formed one group spanning all 22 wires. Each backend returned 256 indexed complex amplitudes and three individual wire probabilities. The rotation generator used seed 75 and the amplitude probe generator used seed 753. Both implementations received the same binary32 angles. [Fixture generator](dense-crossover/run.py) · [Quantsim worker](dense-crossover/worker.rs) · [Raw trials](wide-readout-check-20261204.long-range.csv)

| Backend | Compute (ms) | Process (ms) | Peak RSS (MiB) | Maximum complex-amplitude error | Maximum wire-probability error |
|---|---:|---:|---:|---:|---:|
| Quantsim automatic compact (grouped) | 938.116 | 942.190 | 83.13 | 2.68 × 10⁻¹⁰ | 1.91 × 10⁻⁸ |
| Quantsim explicit dense | 1,010.683 | 1,014.596 | 50.81 | 6.95 × 10⁻¹⁰ | 8.43 × 10⁻⁸ |
| Qulacs 0.6.14 statevector | 1,287.882 | 1,315.378 | 79.30 | Reference | Reference |

The faster Quantsim route here used about 3.8 MiB more peak memory than Qulacs. Quantsim's explicit dense route used about 28.5 MiB less. Across three trials the first backend rotated from automatic compact to Qulacs to explicit dense. Each Quantsim trial was checked against the Qulacs complex128 result in its own round, using the complex values directly without global-phase alignment. These errors describe the probed amplitudes and marginals of this circuit.

## Replaying the workers

Build the two existing native workers and generate the Clifford fixtures from the repository root. The local-phase build helper creates its worker manifest under the ignored target directory. The benchmark environment in this run had Qiskit Aer 0.18.4 and the native Stim executable SHA-256 `97b664d1d23b9a5c29bbdfd0fffe6fc2facb7d49b307e1fbf8e76bb10002bc13`. The existing harnesses supply matched inputs and reference checks for each worker. [Stim build and run commands](random-clifford/run.py) · [Local-phase worker](random-local-wide.rs)

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 RAYON_NUM_THREADS=1
cargo build --release --locked --offline --manifest-path docs/benchmarks/random-clifford/Cargo.toml --target-dir target/audit
CARGO_NET_OFFLINE=true python3 docs/benchmarks/random-local-wide.py --build
target/qedc-env/bin/python docs/benchmarks/random-clifford/generate.py target/cliffwide 2048 10240
for trial in 1 2 3; do
    cliff=qs-auto,stim
    local_modes=auto,aer-mps
    if [ "$trial" = 2 ]; then
        cliff=stim,qs-auto
        local_modes=aer-mps,auto
    fi
    CLIFFORD_WIDTHS=2048,10240 CLIFFORD_METHODS="$cliff" CLIFFORD_CSV="target/cliffwide/replay-$trial.csv" target/qedc-env/bin/python docs/benchmarks/random-clifford/run.py
    RANDOM_LOCAL_WIDTHS=2048,10240 RANDOM_LOCAL_MODES="$local_modes" RANDOM_LOCAL_CSV="target/randomwide/replay-$trial.csv" target/qedc-env/bin/python docs/benchmarks/random-local-wide.py
done
for width in 2048 10240; do
    input="target/cliffwide/$width.stim"
    signed="target/cliffwide/signed-$width.stim"
    python3 docs/benchmarks/random-clifford-witness.py "$input" "$signed" "$width"
    target/audit/release/random-clifford-bench qs-auto "$signed" "$width"
    target/cliffwide/stim stim "$signed" "$width"
done
```

The raw trials used direct blocking process waits. The existing sweep commands above use a 15 ms watchdog poll, which adds latency to reported process times. Their internal compute times and kernel-reported peak RSS have the same definitions.

For the long-range control, use the manifest and Qulacs worker from the [0.4.5 replay archive](comparison-0.4.5/replay-inputs.tar.gz) with the current core. The commands below regenerate the fixed inputs and exercise all three workers once. The [existing comparison driver](comparison-0.4.5/README.md#replay) supplies the amplitude and marginal comparison logic.

```sh
tar -xzf docs/benchmarks/comparison-0.4.5/replay-inputs.tar.gz target/compare-045/dense/Cargo.toml target/compare-045/dense_external.py
cargo build --release --offline --manifest-path target/compare-045/dense/Cargo.toml --target-dir target/audit
python3 -c 'import runpy; runpy.run_path("docs/benchmarks/dense-crossover/run.py")["fixture"](22)'
ops=target/dense-crossover/22.ops
idx=target/dense-crossover/22.idx
target/audit/release/longrange-045 22 8 auto "$ops" "$idx"
target/qulacs-venv/bin/python target/compare-045/dense_external.py Qulacs 22 "$ops" "$idx"
target/audit/release/longrange-045 22 8 dense "$ops" "$idx"
```
