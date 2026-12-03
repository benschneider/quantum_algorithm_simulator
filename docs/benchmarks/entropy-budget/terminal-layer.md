# Two final Hadamards on a 100-qubit signed star

At 26 edges, keeping the phase factor through both terminal H gates reduced median peak process memory from **4,297.75 MB to 2.46 MB**. All 12 randomized stars and the fixed-sign control passed at 27 edges, where the previous allocator refused the dense join. At the full 99 edges, the randomized stars still used 2.46 MB. This generator has 100 input signs and one sign per edge, giving 199 independent choices in bits at its endpoint.

| Star edges | Generator bits | Previous peak RSS | Current peak RSS | Previous evolution | Current evolution |
|---:|---:|---:|---:|---:|---:|
| 22 | 122 | 271.14 MB | 2.46 MB | 149.21 ms | 0.037 ms |
| 24 | 124 | 1,076.49 MB | 2.46 MB | 596.66 ms | 0.037 ms |
| 25 | 125 | 2,150.25 MB | 2.46 MB | 1,197.55 ms | 0.036 ms |
| 26 | 126 | 4,297.75 MB | 2.46 MB | 2,394.43 ms | 0.036 ms |
| 27 | 127 | Refused | 2.46 MB | — | 0.037 ms |
| 64 | 164 | Unmeasured | 2.46 MB | — | 0.045 ms |
| 99 | 199 | Unmeasured | 2.46 MB | — | 0.049 ms |

![Two-H star peak memory before and after, and every size on the new route](terminal-layer-memory.png)

Medians over twelve saved masks, one fresh process per mask on an Apple M1 Max, December 2, 2026. The two final H gates mix the hub and its first leaf. The previous route allocated a state vector for all connected wires. The new route keeps the quarter-turn phases on the graph and combines the four possible input amplitudes for those two wires. Small groups still use dense execution. The bump at 15 edges peaked at 4.70 MB in an individual process. Compact execution starts at 16 edges (17 connected wires).

The fixed-sign 99-edge star used 2.44 MB and evolved in 0.045 ms. For comparison, the plain 99-edge star without terminal H used 2.46 MB and 0.041 ms in the previous sweep, and 2.44 MB and 0.044 ms in this replay. The 10,000-bit phase graph with one terminal H moved from 3.95 MB and 0.585 ms to 3.96 MB and 0.592 ms. Evolution includes automatic selection and construction. Peak RSS includes the whole benchmark process through amplitude lookup. Sampling ran separately.

## Correctness

All 1,004 previous cases and 1,225 added cases completed under the 5 GB budget. Eight complex amplitude probes per circuit gave 17,832 comparisons to the analytic phase sum. The largest absolute complex deviation in units of the input magnitude `2^-50` was 5.01 × 10⁻¹³ or less. On two-H stars using the compact path, it was 1.27 × 10⁻¹⁴ or less.

| Star edges | Same seeded outcomes as previous | Current outcomes matching exact CDF |
|---:|---:|---:|
| 22 | 1,536 / 1,536 | 1,536 / 1,536 |
| 24 | 1,536 / 1,536 | 1,536 / 1,536 |
| 26 | 1,531 / 1,536 | 1,536 / 1,536 |

The old and current public samplers received the same two masks, three seeds and 256 shots per seed. Five outcomes changed at 26 edges, where the old sampler sums floating-point probabilities over 2²⁷ entries. An independent sampler reconstructs the same random draws, selects each equal-mass block directly, and sums four signed amplitudes per output to get the integer probabilities inside that block. The current sampler matched all 4,608 exact full-register outcomes in order. [Per-seed checks](terminal-layer-shots.csv)

## Replay

Run on macOS from the repository root with Python and Matplotlib available. The shot checker defaults to explicit grouped execution as its dense reference. Use `--before /path/to/previous-worker` for a saved pre-change executable compiled with the same shot-verification mode.

```sh
cargo build --release --locked --manifest-path docs/benchmarks/entropy-budget/Cargo.toml --target-dir target
cd docs/benchmarks/entropy-budget
python3 run.py --budget 5000000000 --two-h-replay --output terminal-layer-trials.csv
python3 report-terminal-layer.py
python3 check-terminal-shots.py --output terminal-layer-shots.csv
```

[All 2,229 trials](terminal-layer-trials.csv) · [Previous 5 GB sweep and raw files](phase-entropy-boundary.md)
