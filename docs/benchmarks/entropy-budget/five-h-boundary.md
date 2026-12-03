# Fixed-width signed-star boundary with five terminal Hadamards

This control keeps all 100 wires, the signed-star generator, and the original twelve saved masks. It applies H to the hub and its first four leaves in the final column. With `e` edges, the randomized family has 100 independent input signs and `e` independent edge signs. The all-fixed control has zero generator bits. The final H layer is fixed and invertible, so it adds no generator bits and preserves the distinction between the prepared states.

Five final H gates exceed the compact phase factor’s four-target limit. Automatic execution uses the grouped representation and joins each new leaf to a dense factor on the hub. Creating the 28-wire factor requires a 4,294,967,296-byte complex128 buffer while its 27-wire input still occupies 2,147,483,648 bytes. Their simultaneous 6,442,450,944 bytes exceed the 5,000,000,000-byte live-heap guard. A refusal records the high-water RSS up to that request.

Measured December 2, 2026 on an Apple M1 Max with the production simulator at `4c78da1`. Each randomized row is the median over twelve saved masks. Each fixed row uses a single all-positive mask. GB is decimal.

| Star edges | Randomized bits | Randomized completions | Randomized peak RSS | Fixed-sign completions | Fixed-sign peak RSS |
|---:|---:|---:|---:|---:|---:|
| 25 | 125 | 12/12 | 2.150 GB | 1/1 | 2.150 GB |
| 26 | 126 | 12/12 | 4.298 GB | 1/1 | 4.298 GB |
| 27 | 127 | 0/12 | 4.298 GB before refusal | 0/1 | 4.298 GB before refusal |

The last completed randomized point took 3.648 s median evolution time. All completions selected grouped execution. Across the 26 completed cases, all 208 complex-amplitude probes passed. Maximum scaled absolute deviation was 3.51 × 10⁻⁹. All thirteen 27-edge runs stopped at the live-heap guard.

## Replay

Run on macOS from the repository root. Each circuit runs in a fresh native release process with one Rayon worker, a 5 GB guard, and eight complex-amplitude probes. Each expected amplitude sums all 32 signed quarter-turn terms directly from the authored star. The reported error is measured in units of the input magnitude `2^-50`.

```sh
cargo build --release --locked --offline --manifest-path docs/benchmarks/entropy-budget/Cargo.toml --target-dir target
python3 docs/benchmarks/entropy-budget/run.py --budget 5000000000 --five-h-boundary --output docs/benchmarks/entropy-budget/five-h-boundary.csv
```

[Raw trials](five-h-boundary.csv) · [Same star with two final H gates](terminal-layer.md)
