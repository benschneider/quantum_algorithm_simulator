# Grouped phase amplitude accuracy and ordered sampling cost

On December 3, 2026, the 52-qubit shared-control fixture returned all 64 normalized amplitudes exactly as evaluated by the independent binary64 reference. On mask 0 its natural-order total time fell from 17.35 to 3.31 ms and its shuffled time from 17.38 to 3.30 ms. The baseline had missed the 10⁻⁷ accuracy cutoff in all previously tested 48-, 50- and 52-qubit cases. [Previous rematch](cycle-engine-rematch.md) · [Current verification](grouped-normalization-verification.csv)

| Active qubits | Before, natural / shuffled (ms) | After, natural / shuffled (ms) | Worst relative amplitude error before | After |
|---:|---:|---:|---:|---:|
| 24 | 3.41 / 2.27 | 0.99 / 0.69 | 2.32 × 10⁻¹³ | 2.32 × 10⁻¹³ |
| 26 | 2.36 / 2.36 | 0.71 / 0.71 | 4.78 × 10⁻¹² | 4.78 × 10⁻¹² |
| 28 | 2.96 / 3.10 | 0.80 / 0.82 | 1.40 × 10⁻¹¹ | 0 |
| 40 | 7.92 / 7.98 | 1.77 / 1.78 | 1.09 × 10⁻⁸ | 0 |
| 42 | 8.87 / 8.81 | 1.95 / 1.97 | 2.01 × 10⁻⁸ | 0 |
| 44 | 10.05 / 10.22 | 2.18 / 2.17 | 3.66 × 10⁻⁸ | 0 |
| 46 | 12.04 / 11.56 | 2.53 / 2.41 | 8.13 × 10⁻⁸ | 0 |
| 48 | 13.33 / 13.30 | 2.76 / 2.76 | 1.70 × 10⁻⁷ | 0 |
| 50 | 15.67 / 16.02 | 3.00 / 3.07 | 2.49 × 10⁻⁷ | 0 |
| 52 | 17.35 / 17.38 | 3.31 / 3.30 | 3.57 × 10⁻⁷ | 0 |
| 54 | 0.28 / 0.28 | 0.28 / 0.28 | 0 | 0 |

Times are medians of five fresh processes at mask 0 under the decimal 5 GB guard. Runs alternate which build executes first. Errors are the largest per-probe complex relative errors on occupied addresses across both layouts and all tested masks, without phase alignment or scale correction. At every even width from 40 through 52, two more sign masks were measured once for each layout. The other widths used mask 0. Each process authored the circuit, evolved it through automatic selection, queried 64 amplitudes and sampled 256 shots with seed 42. Quantsim used one Rayon worker on an Apple M1 Max. [276 native trials](grouped-normalization-trials.csv)

## Time and memory at the sampling crossover

| Natural order | Circuit authoring (ms) | Automatic selection and evolution (ms) | 64 amplitude probes (ms) | 256 shots (ms) | Total (ms) | Peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|
| 52 qubits, before | 0.033 | 16.839 | 0.027 | 0.450 | 17.350 | 4.31 |
| 52 qubits, after | 0.033 | 3.015 | 0.026 | 0.234 | 3.309 | 3.60 |

At 52 qubits, building the sampler evaluates the rounded sums for 26 successive Hadamard normalizations and the final sampling table. The new implementation indexes a flat cache by the decision-diagram node and the difference between the running sum's exponent and the weight exponent. The largest exponent shift along a path bounds the number of slots needed. The sparse cache handles graphs that exceed the slot budget. At 54 qubits, the existing sampler draws conditional bits directly and its selection and evolution took 0.046 ms. This accounts for most of the remaining 3.31 versus 0.28 ms gap. [Rounded-sum implementation](../../../crates/quantsim_core/src/core/grouped/independent_sum.rs)

| Natural order, mask 0 | Quantsim (ms / peak MB) | MQT DDSIM (ms / peak MB) | Qiskit Aer MPS (ms / peak MB) |
|---|---:|---:|---:|
| 52 qubits | 3.31 / 3.60 | 5.00 / 83.98 | 58.17 / 80.99 |
| 54 qubits | 0.28 / 2.62 | 8.59 / 83.77 | 63.18 / 80.89 |

External cells are medians of three fresh single-worker runs from this campaign. Each external engine passed its amplitude tolerance and produced 256 on-support shots per trial. RSS includes the binding and runtime. The native readout and external simulators use their own sampling streams. [12 external trials](grouped-normalization-external.csv)

## Numerical and seeded agreement

The compact solver computes the nonzero amplitude of an independent-target phase factor from its count of free bits and its eighth-turn phase. For active widths 28 through 53, both public amplitude representations use that analytic coefficient. The ordered sampler continues to use the sequentially rounded dense cumulative probabilities. Through 27 active wires the compact solver retains the previous public amplitude rounding for direct dense compatibility. [Readout policy](../../../crates/quantsim_core/src/core/grouped/phase.rs)

* All 2,688 probes at 40–52 qubits matched the independently evaluated signed Hadamard sum, including the 1,342 forbidden addresses. The analytic checker evaluates a product of Gaussian-integer numerators and normalizes once. Zero error in the table denotes equality of the compared binary64 values.
* The 28- and 54-qubit controls also matched the analytic result on all 256 probes combined. The 24- and 26-qubit controls returned 256 byte-identical amplitude records compared with the frozen baseline.
* Every one of the 12,800 full-register shot records was byte-identical to its frozen counterpart. The check also verifies circuit and query-address identity and exact shot support. The verification CSV records agreement with ideal-integer CDF draws separately. [Paired results](grouped-normalization-verification.csv) · [Analytic reference](src/bin/tree_verify.rs)

## Replay

Use the release worker from immediately before the normalization change as `BEFORE`. Its SHA-256 is `960bf030f777dba7c06b1219bf935837187075a6c18f89b39b8ebf6351bf7a7d`. The measured candidate worker SHA-256 is `10048472b7fcb78336cddb9de737ee3b7656ff89c3d68643415e189f09f1cc71`. The source masks below are the byte prefixes of the archived capacity inputs. From the repository root, use fresh output paths. The initial commands reproduce the 52-qubit comparison; the measured sweep also includes the widths and masks listed in the table.

```sh
bench=docs/benchmarks/entropy-budget
work=target/replay-grouped-normalization
mkdir -p "$work/masks"
python3 - "$work/masks" <<'PY'
from pathlib import Path
import sys
root = Path(sys.argv[1])
for i, mask in enumerate(["ede0c4f86c739cfec0795285eef8",
                          "df05a47958154dbe66a4e8c05a",
                          "c0e818b957d6a67add5494eb91"]):
    (root / f"mask-{i}.bin").write_bytes(bytes.fromhex(mask))
PY
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" \
  --bin tree_readout --bin tree_verify --bin tree_capacity --target-dir target
sweep() {
  python3 "$bench/tree_sweep.py" --before "$BEFORE" --after target/release/tree_readout \
    --family shared --orders natural shuffled --capacity-mask-dir "$work/masks" \
    --shots 256 --results "$work/trials.csv" --evidence "$work/evidence" "$@"
}
sweep --width 52 --masks 0 --repeats 5
sweep --width 52 --masks 1 2 --repeats 1
python3 "$bench/check-tree-evidence.py" "$work/trials.csv" --evidence "$work/evidence" \
  --compare-shared-cdf --normalized-from 28 --output "$work/verification.csv"
python3 "$bench/compare-cycle-engines.py" 52 54 --layouts natural --engines mqt_dd aer_mps \
  --mask-dir "$work/masks" --repeats 3 --output "$work/external.csv"
```
