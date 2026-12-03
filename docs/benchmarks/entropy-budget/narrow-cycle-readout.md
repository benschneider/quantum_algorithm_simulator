# Shared-control readout at 12–56 qubits

On December 3, 2026, the automatic grouped solver completed the 26-qubit signed shared-control circuit in 2.33 ms at 3.29 MB peak RSS. The previous build took 2.31 s and 2,151 MB in natural wire order. The 28-, 40- and 52-qubit fixtures that previously reached the decimal 5 GB allocation guard completed in both orders. [Trials](narrow-cycle-trials.csv) · [Verification](narrow-cycle-verification.csv)

| Active wires | Before, natural / shuffled (ms) | After, natural / shuffled (ms) | Peak RSS before (MB)¹ | Peak RSS after (MB)¹ |
|---:|---:|---:|---:|---:|
| 16 | 3.22 / 2.67 | 2.25 / 2.25 | 4.95 | 4.90 |
| 18 | 8.05 / 8.41 | 0.99 / 0.93 | 11.27 | 3.06 |
| 20 | 32.61 / 32.42 | 1.24 / 1.24 | 36.49 | 3.24 |
| 22 | 138.03 / 133.68 | 1.61 / 1.57 | 137.20 | 3.23 |
| 24 | 557.13 / 552.87 | 1.96 / 1.98 | 539.87 | 3.29 |
| 26 | 2,313.06 / 2,417.19 | 2.33 / 2.37 | 2,150.68 | 3.29 |
| 28 | Heap guard | 2.98 / 2.97 | — | 3.44 |
| 40 | Heap guard | 8.04 / 8.02 | — | 3.77 |
| 52 | Heap guard | 17.57 / 17.39 | — | 4.34 |
| 54 | 0.28 / 0.27 | 0.29 / 0.28 | 2.67 | 2.69 |
| 56 | 0.29 / 0.29 | 0.30 / 0.28 | 2.67 | 2.69 |

¹ Higher of the two wire-order medians. Each mask-0 time is the median of three fresh single-worker release processes on an Apple M1 Max. Time includes authoring the circuit, evolution, 64 amplitude queries and 256 shots. RSS is the peak of the whole process. The 12-wire control queries all 4,096 amplitudes. Masks 1 and 2 were also tested at 24 and 26 wires. The baseline and candidate timings were collected in separate runs. The implementation changes the active-factor range from 17 through 53 wires. The 16-, 54- and 56-wire rows measure the surrounding routes.

On these same 26-wire fixtures, the earlier external benchmark measured DDSIM at 1.07 ms natural and 121.53 ms shuffled, Aer MPS at 29.62 and 38.97 ms, and Qulacs at 3,765.83 and 3,802.68 ms. The external engines use their native seeded samplers. [External campaign](cycle-engine-comparison.md)

## How the readout works

Given the exterior bits, each independent terminal Hadamard contributes a probability factor of zero, one or two in common units. A binary decision diagram shares equal remaining subproblems in the dense factor’s local wire order. To reproduce dense readout, it also tracks the rounding of the running probability sum. Within one binary exponent, two starting mantissa parities suffice to reproduce every rounded addition. Blocks crossing an exponent boundary are opened. The solver repeats the calculation for each Hadamard normalization and uses a single random draw for the complete factor. The diagram construction has a cumulative budget of 65,536 frontier entries, and each rounded sum allows 131,072 cached transfers. If either limit is exceeded, selection falls back. [Diagram](../../../crates/quantsim_core/src/core/grouped/independent_cdf.rs) · [Rounded accumulation](../../../crates/quantsim_core/src/core/grouped/independent_sum.rs)

## Numerical checks

* On the 28 fixtures where both builds completed, all 9,856 amplitude records and all 7,168 ordered shots matched the frozen baseline. This includes 1,152 amplitude records on the newly optimized 18–26-wire cases.
* Two regression seeds discriminate between dense and ideal cumulative probabilities. At 20 wires, seed 840303 returned address 804279 on shot 123. At 24 wires, seed 56866 returned 2903629 on shot 67. Tests also compare both layouts with spectators, minimum support and occupied amplitude components. [Dense regressions](../../../crates/quantsim_core/tests/narrow_cycle_readout.rs)
* At 32 and 53 wires, an independent reference evolves a 12-wire core and computes the rounding of repeated core blocks across the rest of the register. Across both widths and orders it checked 65,536 amplitudes and 128 ordered shots. [Repeated-core reference](../../../crates/quantsim_core/tests/compact_phase_layer/single_cycle_readout.rs)
* At 28, 40 and 52 wires the frozen build hit the guard. Against normalized analytic amplitudes, maximum relative errors were 1.40 × 10⁻¹¹, 1.03 × 10⁻⁸ and 3.56 × 10⁻⁷. At 52 wires a single factor of 0.9999996438091142 explains the amplitude difference. All 512 shots lay on the correct support. Across the two orders, 512/512, 131/512 and 0/512 shot addresses respectively matched an ideal integer CDF driven by the same random draws. Counts quantify sensitivity of addresses to a CDF boundary shift; they do not estimate distance between distributions.

## Replay

Build the release benchmark worker and checker against the current core. Set BEFORE to the same worker built against core commit `064f711` (measured baseline SHA-256 `db7acc8e78e659447a403c2aa73545aab3eecbe5cfdf20edc5d2853f4210eef4`). Use a fresh CSV and evidence directory for each comparison.

```sh
bench=docs/benchmarks/entropy-budget
cargo build --release --locked --manifest-path "$bench/Cargo.toml" --bin tree_readout --bin tree_verify --target-dir target
unzip -o "$bench/cycle-engine-masks.zip" -d target/cycle-engine-replay-masks
compare() {
  python3 "$bench/tree_sweep.py" --before "$BEFORE" --after target/release/tree_readout \
    --capacity-mask-dir target/cycle-engine-replay-masks --family shared --orders natural shuffled \
    --shots 256 --results target/narrow-replay.csv --evidence target/narrow-evidence "$@"
}
for width in 12 14 16 18 20 22 24 26 28 40 52 54 56; do
  compare --width "$width" --masks 0 --repeats 3
done
for width in 24 26; do compare --width "$width" --masks 1 2 --repeats 1; done
python3 "$bench/check-tree-evidence.py" target/narrow-replay.csv --compare-shared-cdf \
  --evidence target/narrow-evidence --output target/narrow-verification.csv
```
