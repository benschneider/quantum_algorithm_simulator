# Gate-dominant random circuit sweep

December 2, 2026 · Apple M1 Max · native release · automatic compact executor · one Rayon worker.

## Results

All 26 named gates completed five out of five trials on ten independent 10-wire blocks. The Custom row uses an explicit Hadamard matrix. Dense execution accepts it; the compact API rejects explicit matrices. For each row below the block time and peak process RSS are medians of five fresh processes. Connected completions count only the five 100-wire circuits with the same gate distribution on one connected interaction graph. Timings cover planning and evolution.

| Dominant gate | Block time (ms) | Block RSS (MB) | Block solver | Connected completions |
|---|---:|---:|---|---:|
| H | 0.017 | 2.41 | tableau | 5/5 |
| X | 0.018 | 2.41 | tableau | 5/5 |
| Y | 0.017 | 2.41 | tableau | 5/5 |
| Z | 0.018 | 2.41 | tableau | 5/5 |
| SqrtX | 0.159 | 2.61 | grouped | 0/5 |
| SqrtY | 0.104 | 2.49 | grouped | 1/5 |
| SqrtZ | 0.018 | 2.41 | tableau | 5/5 |
| CX | 0.018 | 2.41 | tableau | 5/5 |
| CY | 1.623 | 2.72 | grouped | 0/5 |
| CZ | 0.019 | 2.41 | tableau | 5/5 |
| SWAP | 0.172 | 2.56 | grouped | 0/5 |
| MOVE | 1.608 | 2.72 | grouped | 0/5 |
| SYC | 1.669 | 2.70 | grouped | 0/5 |
| CCNOT | 2.152 | 2.74 | grouped | 0/5 |
| CCZ | 1.097 | 2.67 | grouped | 0/5 |
| Rx | 0.175 | 2.64 | grouped | 0/5 |
| Ry | 0.262 | 2.72 | grouped | 0/5 |
| Rz | 0.203 | 2.67 | grouped | 0/5 |
| CRz | 0.842 | 2.70 | grouped | 0/5 |
| XPow | 0.181 | 2.64 | grouped | 0/5 |
| YPow | 0.271 | 2.72 | grouped | 0/5 |
| ZPow | 0.181 | 2.64 | grouped | 0/5 |
| CXPow | 1.019 | 2.77 | grouped | 0/5 |
| CYPow | 1.647 | 2.74 | grouped | 0/5 |
| CZPow | 0.870 | 2.72 | grouped | 0/5 |
| CCZPow | 1.024 | 2.69 | grouped | 0/5 |
| Custom (H) | — | — | Unsupported | — |

## Equivalent circuits

Each control replaces only occurrences of the dominant gate; it keeps the same operands, preparations and background CZ gates. The first two time columns refer to the ten-block layout. The connected completion counts and peak RSS refer to the single connected layout. A missing completion means the allocation guard stopped the worker, except for the direct custom matrix, which the API rejected.

| Gate | Equivalent form (in execution order) | Direct ms | Equivalent ms | Connected completions, direct / equivalent | Equivalent connected RSS (MB) |
|---|---|---:|---:|---:|---:|
| SqrtX | H, S, H | 0.159 | 0.035 | 0/5 / 5/5 | 2.54 |
| SqrtY | S†, H, S, H, S | 0.104 | 0.065 | 1/5 / 5/5 | 2.82 |
| CY | S† on target, CX, S on target | 1.623 | 0.048 | 0/5 / 5/5 | 2.70 |
| MOVE | SWAP, CZ, S† on both wires | 1.608 | 0.088 | 0/5 / 5/5 | 2.98 |
| SWAP | three alternating CX | 0.172 | 0.035 | 0/5 / 5/5 | 2.54 |
| Custom | built-in H | — | 0.017 | 0/5 / 5/5 | 2.41 |
| CX | H, CZ, H | 0.018 | 0.035 | 5/5 / 5/5 | 2.54 |
| CZ | H, CX, H | 0.019 | 0.032 | 5/5 / 5/5 | 2.54 |
| CCNOT | H on target, CCZ, H on target | 2.152 | 2.251 | 0/5 / 0/5 | — |
| SYC | MOVE then controlled phase of −π/6 | 1.669 | 2.192 | 0/5 / 0/5 | — |
| CXPow(1) | CX | 0.858 | 0.018 | 0/5 / 5/5 | 2.41 |
| CYPow(1) | S† on target, CX, S on target | 1.664 | 0.050 | 0/5 / 5/5 | 2.70 |
| CZPow(1) | CZ | 0.894 | 0.018 | 0/5 / 5/5 | 2.41 |
| CCZPow(1) | CCZ | 1.111 | 1.118 | 0/5 / 0/5 | — |
| XPow(0.5) | H, S, H | 0.174 | 0.033 | 0/5 / 5/5 | 2.54 |
| YPow(0.5) | S†, H, S, H, S | 0.149 | 0.063 | 1/5 / 5/5 | 2.82 |
| ZPow(0.5) | S | 0.163 | 0.017 | 0/5 / 5/5 | 2.41 |

Five fixed Clifford gates and six exact parameter settings missed the tableau on these workloads. The largest time gaps in the block comparison were CZPow(1) versus CZ and CXPow(1) versus CX. Ordinary CCNOT and SYC also reached the connected memory guard. Their equivalent controls reached it too. Both remained on grouped execution on the bounded blocks.

## Method and replay

Each direct 100-wire circuit has 300 target gate slots and 100 background CZ gates. Seeds 53, 103, 197, 311 and 509 set the plus/minus input on every wire, the target operands, gate parameters and background spanning trees. The generator draws the same three distinct wire candidates and angle for every dominant slot for a given seed and layout. Standard parameterized rows use signed random magnitudes from 0.2 to 0.8 in each gate's own units. Fixed and exact-power controls use the values shown. Within a block the first background edge seeds the tree, and later edges connect each new wire to an earlier wire. The connected layout uses one 100-wire block. The bounded layout confines gates to ten contiguous blocks of ten. These timings depend on the complete workload and solver selected.

The 10-wire control uses 30 target and 10 background gates. Every successful compact result was compared over all 1,024 amplitudes with the dense f32 simulation, aligning global phase once per vector (250 circuit comparisons, largest absolute difference 4.77 × 10⁻⁷). Separate dense comparisons covered the original and equivalent forms (90 checks including custom H in both directions; largest difference 4.48 × 10⁻⁷). Wide workers measure planning and evolution without materializing a full-register readout. The 10-wire RSS figures in the raw CSV include correctness checks.

All 765 trials ran in fresh processes with randomized case order per seed. 607 completed, 143 hit a memory guard, and 15 rejected the explicit custom matrix. The worker guards requested heap and checks resident size before large allocations against a decimal 250 MB budget, with 1 MiB headroom on those RSS checks. A stopped run has no completion time or completed peak estimate. The parent independently records whole-process peak RSS for each trial. The raw CSV also gives retained heap and peak evolution heap above the constructed circuit.

Run on macOS from the repository root:

```sh
cargo build --locked --release --manifest-path docs/benchmarks/gate-dominance/Cargo.toml --target-dir target
python3 docs/benchmarks/gate-dominance/run.py
```

[Per-process results](trials.csv) · [Circuit generator and checks](src/main.rs) · [Runner](run.py)
