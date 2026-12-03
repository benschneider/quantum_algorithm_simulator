# Shared-control simulator comparison with scaled verification

On December 3, 2026, Quantsim reproduced the narrow speedup and recovered the wide amplitudes that disappear in ordinary binary64. At 26 qubits DDSIM had the shortest natural-order time (1.06 ms), while Quantsim took 2.27 ms natural and 2.30 ms shuffled. On the 32,768-qubit natural layout Quantsim took 128.25 ms at 21.23 MB RSS and Aer took 130.61 s at 596.20 MB. All 35 fixtures overlapping the original campaign had matching SHA-256 digests.

The [normalization and timing follow-up](grouped-normalization.md) addresses the intermediate-width accuracy issue measured in this run. The first failing even width in the three-mask sweep was 48 qubits. Quantsim's grouped rounding missed the analytic amplitude threshold at 48, 50 and 52 in both layouts. At 54 the conditional solver passed. The table marks failed accuracy checks with †.

## Simulator time

| Qubits | Quantsim auto | MQT DDSIM | Aer MPS | Qulacs dense |
|---:|---:|---:|---:|---:|
| 16 | 2.19 ms / 2.18 ms | 0.85 ms / 2.63 ms | 18.36 ms / 22.48 ms | 40.09 ms / 39.59 ms |
| 24 | 1.85 ms / 1.89 ms | 1.04 ms / 157.09 ms | 28.06 ms / 36.83 ms | 904.80 ms / 903.81 ms |
| 26 | 2.27 ms / 2.30 ms | 1.06 ms / 121.05 ms | 29.54 ms / 38.86 ms | 3.77 s / 3.80 s |
| 28 | 2.89 ms / 3.79 ms | 1.06 ms / 1.47 s | 31.41 ms / 31.94 ms | 5 GB guard / 5 GB guard |
| 30 | 3.35 ms / 3.37 ms | 1.25 ms / 1.96 s | 34.33 ms / 35.57 ms | — |
| 40 | 7.89 ms / 7.96 ms | 1.78 ms / timeout | 45.21 ms / 65.80 ms | — |
| 52 | 17.36 ms † / 17.47 ms † | 4.87 ms / — | 57.88 ms / 87.57 ms | — |
| 54 | 0.28 ms / 0.27 ms | 8.27 ms / — | 61.58 ms / 90.85 ms | — |
| 56 | 0.29 ms / 0.28 ms | 6.91 ms / — | 62.79 ms / 94.82 ms | — |
| 100 | 0.47 ms / 0.47 ms | 4.95 s / — | 102.52 ms / timeout | — |
| 500 | 2.06 ms / 2.01 ms | timeout / — | 533.00 ms / — | — |
| 1000 | 4.03 ms / 3.91 ms | — | 1.11 s / — | — |
| 2000 | 7.86 ms / 7.61 ms | — | 2.40 s / — | — |
| 4096 | 15.97 ms / 15.47 ms | — | 5.67 s / — | — |
| 8192 | 31.94 ms / 30.76 ms | — | 14.38 s / — | — |
| 16384 | 64.06 ms / 62.07 ms | — | 40.84 s / — | — |
| 32768 | 128.25 ms / 124.81 ms | — | 130.61 s / — | — |

## Peak process RSS (decimal MB)

| Qubits | Quantsim auto | MQT DDSIM | Aer MPS | Qulacs dense |
|---:|---:|---:|---:|---:|
| 16 | 4.9 / 4.9 | 83.1 / 83.8 | 80.2 / 80.3 | 31.4 / 31.4 |
| 24 | 3.3 / 3.3 | 83.3 / 99.7 | 80.4 / 80.5 | 432.5 / 432.6 |
| 26 | 3.3 / 3.3 | 83.2 / 92.4 | 80.4 / 80.5 | 1,640.5 / 1,640.5 |
| 28 | 3.4 / 3.4 | 83.1 / 112.8 | 80.4 / 80.2 | 5,087.7 / 5,019.8 |
| 30 | 3.4 / 3.4 | 83.1 / 99.0 | 80.4 / 80.4 | — |
| 40 | 3.7 / 3.8 | 83.3 / 233.0 | 80.6 / 81.1 | — |
| 52 | 4.3 / 4.3 | 83.8 / — | 80.8 / 81.4 | — |
| 54 | 2.6 / 2.6 | 83.7 / — | 80.9 / 81.3 | — |
| 56 | 2.6 / 2.6 | 83.7 / — | 81.0 / 81.5 | — |
| 100 | 2.6 / 2.6 | 85.1 / — | 82.0 / 2,130.9 | — |
| 500 | 3.1 / 3.0 | 95.7 / — | 88.3 / — | — |
| 1000 | 3.5 / 3.5 | — | 98.1 / — | — |
| 2000 | 4.1 / 4.2 | — | 115.3 / — | — |
| 4096 | 5.2 / 5.3 | — | 160.4 / — | — |
| 8192 | 7.4 / 7.6 | — | 227.7 / — | — |
| 16384 | 12.3 / 12.7 | — | 369.4 / — | — |
| 32768 | 21.2 / 21.8 | — | 596.2 / — | — |

## Verification

The primary grid recorded 161 trials. Of these, 150 passed, six completed with an amplitude error above tolerance, and five reached the time or memory guard. The six failures are three repetitions of the 52-qubit mask-0 circuit in each order. All 39,936 shots from the 156 completed trials satisfied the analytic support constraints. External engines use independent pseudorandom streams. Their checks compare support and record per-wire marginal diagnostics. [Per-trial outcomes and errors](cycle-engine-rematch.csv)

**Narrow amplitudes.** On mask 0 at 52 qubits the maximum occupied-amplitude relative error was 3.56191 × 10⁻⁷ in both orders. Aer measured at most 3.43 × 10⁻¹⁴ there. The Quantsim error comes from replaying the grouped statevector's sequential floating-point normalization. Earlier analysis measured a common amplitude scale of 0.9999996438091142 on that fixture. A separate fresh sweep tested every even width from 40 through 52 on three signed input masks and both orders. All 24 cases through 46 passed. All 18 at 48, 50 and 52 failed the amplitude threshold. At 46, the worst error was 8.14 × 10⁻⁸. At 48 it reached 1.71 × 10⁻⁷. The threshold is 10⁻⁷ and the checks use the original phase and magnitude. [Three-mask sweep](cycle-engine-rematch-accuracy.csv) · [Grouped normalization](narrow-cycle-readout.md)

**Compatibility.** On 28 fixtures where the previous Quantsim build had completed, fresh execution matched all 9,856 ordinary amplitude records and all 7,168 ordered shots. Both dense rounding regression seeds passed. The wide Quantsim replay covered 2,000, 4,096, 8,192 and 32,768 wires in both orders. Its 512 ordinary amplitude records and 2,048 full-width seeded samples were byte-identical to the frozen outputs. At the three widest settings it recovered all 192 occupied probes that binary64 had rounded to zero and identified all 192 forbidden probes as exactly zero. [Direct historical comparisons](cycle-rematch-dense-verification.csv) · [Wide evidence digests](cycle-rerun-scaled-verification.csv)

**Independent wide readout.** The Aer verification pass retains the engine's saved MPS and contracts its tensors separately for every probe, carrying an integer exponent throughout. A separate analytic evaluator derives support, magnitude and phase from the authored gates. Occupied probes are compared in complex relative error with no phase alignment. On a forbidden probe, the check measures residual amplitude relative to an occupied address with the same exterior bits. This remains meaningful when a conversion to binary64 would round both values to zero. The 16-qubit shuffled saved-MPS control is separate from the native small-width API in the timed grid. Both Quantsim layouts have an independent analytic check. Aer’s large scaled checks use natural wire order. [Aer scaled verification and timings](cycle-engine-aer-scaled.csv) · [Aer verifier](cycle_engines/verify_aer_scaled.py)

| Natural wires | Occupied / forbidden probes | Quantsim scaled lookup (ms) | Aer scaled contraction (ms) | Aer max relative complex error on occupied probes |
|---:|---:|---:|---:|---:|
| 2,000 | 32 / 32 | 0.96 | 32.98 | 2.84e-13 |
| 4,096 | 32 / 32 | 1.95 | 67.19 | 6.98e-13 |
| 8,192 | 32 / 32 | 3.30 | 134.72 | 8.89e-13 |
| 32,768 | 32 / 32 | 14.70 | 548.02 | 5.81e-13 |

These are 64-probe readout timings after state preparation. Aer contracts saved tensors in NumPy with prepared address bits. Quantsim queries the grouped state through its Rust API. At 32,768 qubits the largest Aer phase error was 1.87 × 10⁻¹³ radians. Quantsim returned exact zeros on forbidden probes. The scaled Aer contraction resolved small cancellation residuals on all 32 forbidden probes. The largest relative to its same-exterior occupied amplitude was below 2⁻¹⁶⁶⁴²¹. All 256 Aer shots were supported.

## Method and replay

The four engines received the same signed path, two closing edges, terminal Hadamards, physical layout and probe addresses. All used one CPU worker and seed 42. Each timed run includes authoring, evolution, 64 complex amplitude queries and 256 full-register shots. Quantsim used automatic dispatch throughout. Aer used double-precision MPS, DDSIM used decision diagrams at approximation fidelity 1, and Qulacs used a dense complex128 statevector. Quantsim's ordinary amplitude API supplies its timed column. [Original workload and adapters](cycle-engine-comparison.md) · [Primary trials](cycle-engine-rematch.csv)

Each cell reports natural / shuffled wire order. The 16-, 24- and 26-qubit mask-0 results use medians of three fresh processes for each engine. Quantsim also has three trials at 52, 54 and 56. Other cells have one process. Mask-1 and mask-2 repeats at 24 are in the CSV. Peak RSS uses decimal MB and includes Python and its loaded libraries for the external engines. The primary limits are 5,000,000,000 bytes of process RSS and 45 seconds of process wall time. An engine/layout stops scaling after its first resource limit. A dash indicates an unrun case. The 32,768-qubit natural-order Aer extension used a 240-second ceiling. Its simulator time ends before the separate scaled verification pass.

The checkout was Quantsim 0.4.5 on base commit `064f71129e488d3c74ccc264dd8beef7b84874e3` with the narrow and scaled readout changes. Native release worker SHA-256 values were `960bf030f777dba7c06b1219bf935837187075a6c18f89b39b8ebf6351bf7a7d` (tree_readout) and `6b75c8a77cdd35fdad79dc1a9b63927237b6503dec56e9f17c909ce75c553c25` (tree_capacity). External versions were Qiskit 2.6.2, Aer 0.18.4, MQT DDSIM 2.7.0, MQT Core 3.11.0 and Qulacs 0.6.14.

Run from the repository root on macOS with the environments in the [original replay instructions](cycle-engine-comparison.md#replay). Use fresh CSV destinations so stored rows cannot be mistaken for reruns.

```sh
bench=docs/benchmarks/entropy-budget
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --target-dir target --bin tree_readout --bin tree_capacity
unzip -o "$bench/cycle-engine-masks.zip" -d target/rematch-masks
run() { python3 "$bench/compare-cycle-engines.py" --mask-dir target/rematch-masks --output target/rematch.csv "$@"; }
run 16 24 26 --repeats 3
run 28 40 52 54 56 100 500 2000 4096 8192
run 32768 --engines quantsim
run 24 --mask 1
run 24 --mask 2
run 30 1000
run 52 54 56 --engines quantsim --repeats 3
run 16384 --engines quantsim
run 16384 --layouts natural --engines aer_mps
python3 - <<'PYMASK'
from pathlib import Path
Path('target/rematch-masks/mask-1.bin').write_bytes(bytes.fromhex('df05a47958154dbe66a4e8c05a'))
Path('target/rematch-masks/mask-2.bin').write_bytes(bytes.fromhex('c0e818b957d6a67add5494eb91'))
PYMASK
for mask in 0 1 2; do
  python3 "$bench/compare-cycle-engines.py" 40 42 44 46 48 50 52 --engines quantsim \
    --mask "$mask" --mask-dir target/rematch-masks --output target/rematch-accuracy.csv
done
verify_aer() {
  target/release/tree_capacity "$1" "$2" target/rematch-masks/mask-0.bin --family shared --write-fixture target/rematch-fixture.txt
  target/qedc-env/bin/python "$bench/cycle_engines/verify_aer_scaled.py" target/rematch-fixture.txt "$2" target/rematch-aer-scaled.csv
}
verify_aer 16 shuffled
for n in 2000 4096 8192 32768; do verify_aer "$n" natural; done
```

For the independent Quantsim exponent, phase and shot checks, run the [scaled worker replay](scaled-amplitudes.md#reproduction) on both wire orders. The [narrow dense replay](narrow-cycle-readout.md#replay) includes the reference binary identity and extra source masks.
