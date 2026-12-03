# Production signed-star replay under 5 GB

December 2, 2026, Apple M1 Max. The public compact simulator completed all 774 matched 100-qubit cases, up from 725. All 49 newly completed cases were stars. On the 26-edge star the median retained heap fell from 2,147,502,572 to 8,470 bytes. The flat input and single hub let the grouped route store the two possible hub-conditioned products using one sign and quarter-turn per participating wire.

| Circuit | Generator bits | Before / after fits | Before / after evolution (ms) | Before / after peak RSS (MB) |
|---|---:|---:|---:|---:|
| Star, 12 edges | 112 | 12 / 12 | 0.133 / 0.139 | 2.65 / 2.62 |
| Star, 16 edges | 116 | 12 / 12 | 1.491 / 0.0250 | 6.82 / 2.34 |
| Star, 22 edges | 122 | 12 / 12 | 93.79 / 0.0247 | 271.16 / 2.34 |
| Star, 26 edges | 126 | 12 / 12 | 1,501.97 / 0.0246 | 4,297.76 / 2.34 |
| Star, 27 edges | 127 | 0 / 12 | guarded / 0.0259 | — / 2.34 |
| Star, 30 edges | 130 | 0 / 12 | guarded / 0.0242 | — / 2.34 |
| Star, 64 edges | 164 | 0 / 12 | guarded / 0.0247 | — / 2.33 |
| Star, 99 edges | 199 | 0 / 12 | guarded / 0.0255 | — / 2.33 |
| Fixed-sign star, 26 edges | 0 | 1 / 1 | 1,505.64 / 0.0215 | 4,297.72 / 2.31 |
| Fixed-sign star, 27 edges | 0 | 0 / 1 | guarded / 0.0200 | — / 2.33 |
| Chain, 99 edges | 199 | 12 / 12 | 0.1066 / 0.1000 | 2.51 / 2.44 |
| Graph, direct CZ | 5,050 | 12 / 12 | 0.0841 / 0.0846 | 2.92 / 2.88 |
| Same graph, H–CX–H | 5,050 | 12 / 12 | 0.1954 / 0.2041 | 3.90 / 3.83 |

Medians span twelve saved masks for each random point and one input per fixed-sign control. Each worker had one Rayon thread and a 5,000,000,000-byte allocation guard. Timing covers planning and evolution from the prepared circuit. Peak resident memory covers the entire fresh worker including eight amplitude probes. All 6,192 complex-amplitude probes passed with maximum relative error 3.56 × 10⁻¹⁴. For every previously completed run, gate count, public route and maximum amplitude error matched the saved record.

Across the 204 chain controls the median paired time ratio (after / before) was 0.974. Across 181 direct CZ and 181 H–CX–H tableau controls it was 1.072 and 1.078. These runs occurred separately. A second comparison alternated the baseline at `22cbb4d` and optimized release workers on all 362 graph inputs. Each input had eight fresh-process pairs, four in each order, with inputs shuffled between rounds. Across the 2,896 pairs, median paired runtime increased by 10.9% for direct CZ and 10.2% for H–CX–H (median absolute differences 1.08 and 1.29 µs). At 5,050 bits those increases were 1.2% and 2.3%. The three control families kept their routes, retained state sizes and amplitude errors.

[Saved replay](replay-5gb.csv) · [Saved wide stars](wide-stars-5gb.csv) · [Optimized replay](production-star-optimized.csv) · [Optimized wide stars](production-star-optimized-wide.csv)

Run from the repository root on macOS:

```sh
cargo build --release --locked --manifest-path docs/benchmarks/entropy-budget/Cargo.toml --target-dir target
python3 docs/benchmarks/entropy-budget/run.py --budget 5000000000 --output docs/benchmarks/entropy-budget/production-star-optimized.csv
python3 docs/benchmarks/entropy-budget/run.py --budget 5000000000 --wide-stars --output docs/benchmarks/entropy-budget/production-star-optimized-wide.csv
```
