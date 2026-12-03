# Why the fifth H changes the star’s memory use

Moving a single Hadamard on a spectator wire changed a 26-edge star from **4.298 GB to 2.56 MB** peak RSS. The spectator has no edge. Its H commutes with every gate between the two placements, so both circuits have the same final state and the same 184 gates. The original selector counted distinct trailing Hadamards before checking which wires belong to the connected phase graph.

| H targets on the 100-wire star | 26 edges, peak RSS | Complex slots after evolution | 27 edges |
|---|---:|---:|---:|
| Hub and three leaves | 2.54 MB | 146 | 2.54 MB |
| Hub and four leaves | 4,297.82 MB | 134,217,874 | Guard refused |
| Four leaves | 2.54 MB | 146 | 2.54 MB |
| Five leaves | 4,297.82 MB | 134,217,874 | Guard refused |
| Hub, three leaves and spectator q99, all H gates last | 4,297.82 MB | 134,217,874 | Guard refused |
| Same H on q99 immediately after its signed preparation | 2.56 MB | 146 | 2.56 MB |

The 26-edge graph has 27 connected wires and 73 spectators. The compact representation uses 146 complex slots for the spectators and discrete phase data for the connected group. The fallback adds 2²⁷ complex slots. At 27 edges, creating the next dense factor requires a 4.295 GB output while its 2.147 GB input remains live. All three refusals occurred during this join, before simulation reached the terminal H gates. [Earlier twelve-mask boundary](five-h-boundary.md) · [Selector](../../../crates/quantsim_core/src/core/grouped/phase_prefix.rs)

The production selector now applies a spectator H directly to its independent factor. For five genuinely connected targets, conditioning on the hub bit leaves every leaf in its own single-wire state. The star is therefore a sum of at most two product states, and any final layer of single-wire gates preserves this form. This gives a candidate for the connected case even when all leaves receive H. Extending the current general layer directly would need wider phase signatures and eight times as many ordered-sampling entries per added target. Each row currently contains 4ᵏ phase signatures times 2ᵏ outcomes. [Ordered sampler](../../../crates/quantsim_core/src/core/grouped/layer_cdf.rs)

## Baseline checks

Measured December 2, 2026 on Apple M1 Max, native release with one Rayon worker and a 5 GB guard. The table uses mask 0 in all six schedules. The replay also includes the first three saved masks at 18 edges. All 27 completed circuits passed eight full-register complex-amplitude checks against independent sums over the 16 or 32 pre-H terms. The largest scaled deviation over 216 probes was 8.84 × 10⁻¹⁰ in units of the initial amplitude. Each worker reported the actual retained complex slot count, which distinguishes the two representations within the public grouped route. [Raw trials](star-outliers.csv)

## Spectator replay at `97685c0`

On the same machine and sign mask, counting only connected Hadamards let the late spectator use the compact route at all three widths. Peak RSS covers the worker through eight amplitude probes. The timer covers evolution only. Timings below are individual runs.

| Signed star edges | Previous peak RSS | Production peak RSS | Previous evolution | Production evolution |
|---:|---:|---:|---:|---:|
| 18 | 19.50 MB | 2.56 MB | 12.56 ms | 0.043 ms |
| 26 | 4,297.82 MB | 2.59 MB | 3,233.12 ms | 0.054 ms |
| 27 | 5 GB guard refused allocation | 2.59 MB | — | 0.057 ms |

All 30 placement and routing checks passed at that revision, including the two five-connected-H controls that hit the guard at 27 edges. A separate readout check used three sign masks at each width. Moving the spectator H from before the edges to the end reproduced all 72 complex-amplitude probes bit for bit. All 6,912 ordered shots matched an independent sampler using integer probability weights. At 26 edges the previous dense sampler differed from that reference on 12 of 2,304 shots. [Production trials](star-outliers-production.csv) · [Baseline trials](star-outliers.csv)

The commands below reproduce the spectator replay in a checkout of `97685c0`. The [hub-split replay](hub-split.md) covers the five connected Hadamards.

```sh
cargo build --release --locked --manifest-path docs/benchmarks/entropy-budget/Cargo.toml --target-dir target
python3 docs/benchmarks/entropy-budget/run-star-outliers.py
```
