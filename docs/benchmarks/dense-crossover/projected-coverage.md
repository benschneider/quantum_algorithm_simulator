# Reusing block coverage across consecutive splits

The subsequent [packed real norm comparison](real-mass.md) profiles repeated public amplitude calls. Apply its baseline patch before replaying this experiment on the updated source.

December 5, 2026, Apple M1 Max. After a gate, the grouped solver can sometimes detach several independent wires in succession. Previously each check started by reading the smaller state to locate its nonzero blocks. The [updated split loop](../../../crates/quantsim_core/src/core/grouped/split.rs) derives a bound on the remaining occupied addresses from the row it just kept. This saves a scan with constant additional storage. Coverage expires at the end of the loop. Each new gate starts with a fresh check.

## Why the bound is safe

Divide the parent addresses into 64 equal blocks of B entries. Removing a bit below the block boundary retains half of each block. These halves occupy the same block numbers in the child, whose block length is B/2. Removing a bit at or above the boundary selects 32 whole parent blocks. Each occupies two adjacent child blocks. Marking both covers all possible nonzeros. Induction gives the same bound for a sequence of splits. An extra mark can cost work. A clear bit certifies emptiness.

There are two masks. One tracks numerical nonzeros for the split check, and the other includes negative zeros for bitwise copying. Scaling by a finite positive real preserves positive zeros. The next check finds the pivot again in the rounded row, keeps the original tie rule and tests proportionality with the same arithmetic. Nonfinite ratios still get a full comparison. If the numeric bound is unavailable, covers more than 16 blocks or has blocks smaller than eight entries, the next check uses the usual probe. A missing transfer mask allows a full copy. No state-size threshold, memory allowance or dispatch rule changed.

## Runtime and peak memory

[Five alternating rounds](projected-coverage-budget.csv) include widths 12–22, 1/4/8 workers and both memory policies. The table gives before / after for 22 wires and eight extra gates, using median evolution time in a fresh process, excluding export and sampling. Peak is the largest process RSS reported by wait4 across those runs and worker counts. Tight allows 64 MiB of group storage plus 64 KiB of headroom. Fresh is unrestricted. The baseline includes [parallel compaction](compact-halves.md).

| Circuit | Policy | 1 worker (ms) | 4 workers (ms) | 8 workers (ms) | Peak (MiB) |
|---|---|---:|---:|---:|---:|
| CX | fresh | 91.12 / 88.64 | 43.87 / 43.91 | 33.66 / 30.55 | 99.4 / 99.4 |
| CX | tight | 88.73 / 86.18 | 36.75 / 37.32 | 27.38 / 25.15 | 67.4 / 67.3 |
| CZ | fresh | 52.05 / 49.18 | 38.79 / 35.93 | 27.61 / 25.93 | 99.4 / 99.4 |
| CZ | tight | 55.79 / 53.03 | 37.96 / 35.16 | 26.59 / 24.83 | 67.4 / 67.4 |
| Toffoli | fresh | 114.06 / 109.24 | 58.16 / 48.05 | 41.46 / 38.49 | 115.4 / 115.4 |
| Toffoli | tight | 100.02 / 95.75 | 46.65 / 43.11 | 32.60 / 29.89 | 67.4 / 67.4 |
| Rotated CZ | fresh | 52.71 / 52.50 | 34.73 / 33.97 | 24.67 / 24.45 | 99.5 / 99.5 |
| Rotated CZ | tight | 56.41 / 56.63 | 33.58 / 30.49 | 23.05 / 22.99 | 67.4 / 67.4 |

[Twelve shuffled rounds](projected-coverage-recheck.csv) at 22 wires randomize fixture and build order with seed 311. Tight cases follow. Faster rounds compare matched runs. These are local observations.

| Circuit | Workers | Before (ms) | After (ms) | Change | Faster rounds |
|---|---:|---:|---:|---:|---:|
| CX | 1 | 89.90 | 86.94 | -3.3% | 12/12 |
| CX | 4 | 39.68 | 37.31 | -6.0% | 10/12 |
| CX | 8 | 27.52 | 25.69 | -6.6% | 12/12 |
| CZ | 1 | 56.86 | 53.97 | -5.1% | 12/12 |
| CZ | 4 | 36.70 | 35.07 | -4.4% | 11/12 |
| CZ | 8 | 26.73 | 24.93 | -6.7% | 11/12 |
| Toffoli | 1 | 101.12 | 97.14 | -3.9% | 11/12 |
| Toffoli | 4 | 47.17 | 43.43 | -7.9% | 11/12 |
| Toffoli | 8 | 32.93 | 30.29 | -8.0% | 12/12 |
| Rotated CZ | 1 | 57.22 | 57.08 | -0.2% | 6/12 |
| Rotated CZ | 4 | 33.73 | 34.93 | +3.6% | 4/12 |
| Rotated CZ | 8 | 23.20 | 23.16 | -0.1% | 6/12 |

At eight workers tight CX, CZ and Toffoli improved by 6.6%, 6.7% and 8.0%, with 12, 11 and 12 wins respectively. The corresponding unrestricted improvements were 5.3%, 6.7% and 6.0%. One and four workers also saw lower medians for these three families. The populated CZ control has no consecutive checks at these widths. Its eight-worker tight median was nearly unchanged, and its four-worker tight median increased by 3.6% with only four wins. The unrestricted four-worker control went in the opposite direction (−6.5%). These results support the change for repeated sparse splits. They give limited evidence for a timing effect in the populated control.

## Which scans disappeared?

[Instrumented runs](projected-coverage-profile.csv) track each split check on factors of at least 16 wires. Six shuffled rounds record the sequence of step numbers, widths, pivot addresses and detached local wire indices, including failed checks. Digests match across builds and worker counts for each family and policy. The table uses eight workers with the tight policy. Times are median sums spent obtaining the maps, excluding projection at the preceding split. Full evolution above includes that cost.

| Circuit | First checks | Follow-ups | Reused | First maps (ms) | Follow-up maps (ms) |
|---|---:|---:|---:|---:|---:|
| CX | 10 | 5 | 5 | 6.4954 / 6.4296 | 1.7406 / 0.0001 |
| CZ | 10 | 5 | 5 | 6.3624 / 6.3508 | 1.7183 / 0.0001 |
| Toffoli | 11 | 10 | 10 | 6.7155 / 6.8076 | 2.5087 / 0.0002 |
| Rotated CZ | 5 | 0 | 0 | 0.0017 / 0.0023 | 0.0000 / 0.0000 |

## Checks and replay

The core passed 429 release tests. New tests exercise all bit positions and both sides at widths 10, 13 and 16, signed zeros and subnormals, unit and √2 scales, exact pivot and split decisions, a subsequent bitwise transfer and fallback conditions. Clippy completed with 18 existing warnings. The [checks](projected-coverage-checks.txt) cover 25,542,656 complex amplitudes and 8,192 shots at seed 42 for each accepted policy, build and worker count. The one-byte-short allowance still fails at the expected gate. [Position controls](projected-coverage-positions.csv) cover 72 cases with one and four workers. The 32 portable fixtures in Node retain identical output bytes across builds. Native and portable outputs agree numerically, with the existing differences in zero signs on 6,642 amplitudes in the first 28 fixtures and 395,264 in the four populated fixtures. Shots agree across platforms. The browser UI was outside this check.

See the independent [H₂ worker comparison](../chemistry-readout/workspace-loads.md) for a full sweep on smaller circuits with the same production build. To replay, apply the [baseline patch](projected-coverage-baseline.patch) to a separate source tree. Follow the [native and portable replay](compact-halves.md#verification-and-replay) for production comparisons, omitting its baseline patch and stage timers. For coverage timings instrument two additional copies with separate Cargo targets, one with the baseline patch and one with the update. Rebuild the rejoin_capacity.rs workers in those trees after instrumentation.

```sh
b=docs/benchmarks/dense-crossover
s=crates/quantsim_core/src/core/grouped/split.rs
python3 "$b/profile_split_maps.py" instrument "/tmp/old-tree/$s"
python3 "$b/profile_split_maps.py" instrument "/tmp/new-tree/$s"
# Build each native diagnostic worker from its respective tree.
python3 "$b/profile_split_maps.py" /tmp/old/worker /tmp/new/worker
cargo test --release --lib --tests --manifest-path crates/quantsim_core/Cargo.toml --locked --offline
```
