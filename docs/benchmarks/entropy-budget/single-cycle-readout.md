# Exact readout on a signed phase ring

Closing an alternating chain with one controlled quarter turn previously exhausted the 5 GB allocation budget at both 54 and 100 wires. Automatic grouped readout now finishes all four wide rings. At 100 wires it retains 7,232 bytes of state in either wire order. [Individual native trials](ring-trials.csv)

| Active wires | Layout | Open chain before / after (ms) | Closed ring before | Closed ring after (ms) | Ring peak RSS before / after (MB) | Cold ring minimum after (µs) |
|---:|---|---:|---|---:|---:|---:|
| 12 | Natural | 0.187 / 0.194 | 0.343 ms | 0.343 | 3.10 / 3.10 | 39.2 |
| 12 | Shuffled | 0.326 / 0.337 | 0.337 ms | 0.336 | 3.10 / 3.10 | 38.2 |
| 54 | Natural | 0.239 / 0.239 | Heap guard | 0.285 | 4,298 / 2.64 | 12.8 |
| 54 | Shuffled | 0.320 / 0.315 | Heap guard | 0.277 | 4,298 / 2.65 | 13.8 |
| 100 | Natural | 0.404 / 0.413 | Heap guard | 0.494 | 4,298 / 2.75 | 33.7 |
| 100 | Shuffled | 0.556 / 0.552 | Heap guard | 0.483 | 4,298 / 2.72 | 34.0 |

Each time is the median of five fresh, single-worker release processes on one fixed signed circuit. Timing covers authoring, automatic evolution, amplitude lookup and 256 ordered shots. Grouped states also time their first minimum-supported-address and stride query, included in the total. The natural open chain uses the existing two-weight MPS route, which has no public minimum query. At 12 wires the worker queries all 4,096 addresses. At larger widths it queries 32 unconstrained and 32 supported addresses. Peak RSS is the OS high-water mark in decimal MB. Each failed baseline circuit ran once and reached its heap guard before readout, so it has no end-to-end runtime.

## Why one cycle fits

After fixing the wires outside the terminal Hadamard layer, each target has an independent one-wire transform. The support calculation connects targets to the outside wires that determine their phases. When that graph has one cycle, omitting one edge leaves a forest. Fixing the omitted edge's control to 0 or 1 restores its phase at the target. A partial address has support if either allowed control value passes the existing forest calculation. All edges still enter the amplitude and sampling calculations.

This extends the existing admission rule for non-star phase factors with more than 53 active wires and at least five distinct, mutually independent terminal H targets. This measured build fell back at a second independent cycle. The [two-cycle follow-up](shared-cycle-readout.md) extends admission when one exterior control breaks both cycles. An edge joining two targets still triggers fallback. Signed inputs force the minimum address above zero in the measured circuits. [Implementation and exhaustive support test](../../../crates/quantsim_core/src/core/grouped/independent.rs)

## Verification and replay

The independent checker reproduced all 256 amplitude probes and all 1,024 ordered shots across the four wide ring fixtures exactly. The 12-wire rings retained their existing dense grouped route and agreed with the mathematical reference to a maximum relative amplitude error of 5.89 × 10⁻¹⁵. The eight workloads that completed on both builds had byte-identical evidence files. A separate 54-wire regression uses an exhaustively evolved 12-wire core to check 65,536 amplitudes, four minimum addresses and 1,024 ordered shots across open and closed fixtures in both orders. [Verification CSV](ring-verification.csv) · [Dense-reference regression](../../../crates/quantsim_core/tests/compact_phase_layer/single_cycle_readout.rs)

Build the same [worker](src/bin/tree_readout.rs) twice, once against core commit `0df745fb7124aad4f9c63c3321b9355c3535abf1` and once against the candidate. The [driver](tree_sweep.py) uses the existing macOS 5,000,000,000-byte guards. Mask 0 supplies the preparation signs and path-edge signs. The closing edge has a fixed positive quarter turn. The wire permutation uses seed 4517 and sampling uses seed 42. With the two executable paths in `BEFORE` and `AFTER`, run from the repository root using a fresh results path.

```sh
bench=docs/benchmarks/entropy-budget
for width in 12 54 100; do
  python3 "$bench/tree_sweep.py" --before "$BEFORE" --after "$AFTER" \
    --width "$width" --family chain ring --orders natural shuffled --masks 0 \
    --shots 256 --repeats 5 --measure-support --results target/ring-replay.csv \
    --evidence target/ring-replay-evidence
done
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --bin tree_verify --target-dir target
python3 "$bench/check-tree-evidence.py" target/ring-replay.csv \
  --evidence target/ring-replay-evidence --output target/ring-replay-verification.csv
```

The recorded release workers have SHA-256 digests `918b10c7935e619c3a43a3577a0b4e3047f59599d98252ca8c484cbf0fd8b7cb` (baseline) and `46c15f85440caa3e937827e2ddda3996c696848b3b164abd2883872af8bc3fc1` (candidate).
