# Sharing the work of attaching and releasing wires

The [bounded transfer comparison](compact-blocks.md) measures skipping unchanged blocks during in-place compaction. Apply its baseline patch before replaying the preceding results.

December 5, 2026. The [previous direct-write change](direct-rows.md) improved growing chains and pairs but coincided with a slower repeated split at 22 wires and four workers. This fixture repeatedly detaches and reattaches a leaf across two joined trees. None of its joins uses the direct-write kernel. We isolated the indexing change, profiled the work and measured a combination of three changes to the existing operations. No gate pattern is required.

## What caused the extra time?

A [12-round comparison](split-workers-index.csv) randomized the order of three production builds and five fixtures using seed 311. The repeated-split median was 50.81 ms with growth and clearing, 53.02 ms with direct writes and 53.03 ms with direct writes and the original fresh indexing restored. The [isolated change](split-workers-index.patch) did not recover the earlier time. A [previous runtime toggle](direct-rows.md#separating-kernel-and-build-effects) recorded zero eligible direct writes. These results do not identify a particular compiler or hardware cause.

The [instrumented builds](split-workers-profile.patch) time operations touching a group with at least 18 wires after the join. The join timer includes allocation, population and metadata. Apply includes the gate, normalization and split precheck. Split check includes block coverage, pivot and proportionality checks, bookkeeping and diagnostic output, excluding the separately timed transfer. The transfer timer includes any remainder allocation, copying and replacing the old vector. Each value is the median of per-process sums over six shuffled rounds. Medians need not sum to the total. The instrumented build may change timings. [Stage samples](split-workers-stages.csv)

| Fixture | Workers | Build | Join (ms) | Apply (ms) | Split check (ms) | Transfer (ms) | Total (ms) |
|---|---:|---|---:|---:|---:|---:|---:|
| split | 4 | Clearing | 12.37 | 14.65 | 16.02 | 8.65 | 51.88 |
| split | 4 | Direct | 14.83 | 14.54 | 15.97 | 8.62 | 54.18 |
| split | 4 | Shared | 9.59 | 15.07 | 11.75 | 6.22 | 43.14 |
| split | 8 | Clearing | 9.63 | 8.58 | 16.58 | 8.75 | 43.72 |
| split | 8 | Direct | 10.74 | 8.37 | 16.64 | 8.72 | 44.59 |
| split | 8 | Shared | 8.77 | 8.88 | 9.72 | 5.78 | 33.31 |
| three | 4 | Clearing | 11.04 | 18.27 | 18.51 | 13.48 | 61.57 |
| three | 4 | Direct | 11.58 | 17.72 | 18.50 | 13.55 | 61.51 |
| three | 4 | Shared | 12.00 | 18.78 | 13.69 | 9.41 | 54.23 |
| three | 8 | Clearing | 10.86 | 11.00 | 19.07 | 13.55 | 54.72 |
| three | 8 | Direct | 10.89 | 10.91 | 19.14 | 13.73 | 54.78 |
| three | 8 | Shared | 10.97 | 11.19 | 11.52 | 8.82 | 42.81 |
| return | 4 | Clearing | 13.33 | 15.57 | 4.67 | 7.79 | 43.40 |
| return | 4 | Direct | 12.47 | 15.44 | 4.70 | 7.93 | 42.13 |
| return | 4 | Shared | 7.97 | 15.73 | 5.24 | 5.03 | 35.41 |

The 22-wire split on four workers spent 2.46 ms more in joins after the direct-write change. Gate application, split check and transfer each changed by less than 0.2 ms. The new implementation reduced those joins from 14.83 to 9.59 ms, split checks from 15.97 to 11.75 ms and transfers from 8.62 to 6.22 ms. The larger overall gain comes from addressing each source of work. In the three-input case the join cost changes little and faster checks and transfers account for the gain. The return fixture attaches a wire to an already populated chain. Its split check became slightly slower while join and transfer improved.

## Sharing work without changing the split decision

The changes reuse the existing threshold of 262,144 amplitudes and at least four native workers. The solver uses the calling pool. WebAssembly and smaller pools keep the sequential behavior. There is no new allocation policy, recognition rule or tolerance.

* In the [fresh tensor product](../../../crates/quantsim_core/src/core/grouped.rs), a two-entry low input has only two possible rounded products with complex one. Compute these once, as in the serial implementation. Each worker writes the appropriate product times the corresponding high input. Other low widths use the existing formula. This preserves the leading multiplication and its signs of zero.
* The [split check](../../../crates/quantsim_core/src/core/grouped/split.rs) covers nonzero entries using 64 equal-sized blocks. It inspects blocks sequentially until the first empty one. Finding an empty block requires reading that entire block. On a large factor the remaining scans can share workers. Combining masks with bitwise OR preserves each occupied bit. Dense prefixes still exit at the seventeenth occupied block. Dense suffixes can perform extra work after the first empty block. The final decision remains the same, including a nonzero subnormal in the last block.
* A successful split into a fresh buffer writes the surviving row in parallel using the existing address mapping. Selecting a side inserts its bit into the destination index to recover the source index. Each worker reads its entry and multiplies by the same scale. The reserved capacity holds the full result. An in-place transfer under a tight allowance still uses the previous ordered compaction.

## Uninstrumented runtime and memory

Before / after compares direct writes with the additional changes above. Each observation is a fresh process on an Apple M1 Max, timing the complete public grouped evolution after fixture construction, including worker startup. Peak RSS is read before exporting results. Four timed rounds alternate the order of builds, fixtures and worker counts. A separate verification round is excluded. Times are medians and memory is the largest peak. [All 36 fixtures](split-workers.csv) use the [same circuits](group_growth.rs) as the previous comparison. Independent chains each have the listed width.

| Wires per group | Circuit | 1 worker (ms) | 4 workers (ms) | 8 workers (ms) | Peak at 8 (MiB) |
|---:|---|---:|---:|---:|---:|
| 18 | return | 4.91 / 4.92 | 2.90 / 2.65 | 3.10 / 2.71 | 13.0 / 11.0 |
| 18 | split | 5.29 / 5.31 | 3.54 / 2.81 | 3.52 / 3.00 | 11.1 / 11.1 |
| 18 | three | 6.57 / 6.58 | 4.24 / 3.81 | 4.68 / 4.67 | 13.1 / 13.1 |
| 20 | return | 20.72 / 20.49 | 10.97 / 9.44 | 8.84 / 7.79 | 31.1 / 31.1 |
| 20 | split | 22.83 / 22.83 | 14.04 / 11.62 | 12.08 / 8.71 | 27.1 / 27.1 |
| 20 | three | 28.12 / 27.94 | 15.27 / 13.92 | 14.45 / 11.58 | 31.1 / 31.2 |
| 22 | balanced | 10.10 / 9.97 | 7.74 / 7.59 | 6.88 / 6.67 | 67.3 / 67.4 |
| 22 | chain | 16.68 / 16.80 | 8.52 / 8.29 | 8.80 / 9.17 | 71.2 / 71.2 |
| 22 | independent | 33.23 / 33.37 | 17.76 / 17.61 | 18.42 / 18.76 | 139.1 / 139.3 |
| 22 | mixed | 423.62 / 431.24 | 130.85 / 135.18 | 102.07 / 101.99 | 71.4 / 71.5 |
| 22 | offset | 16.38 / 16.27 | 11.24 / 13.75 | 15.22 / 15.65 | 75.1 / 75.1 |
| 22 | pairs | 15.51 / 15.38 | 7.30 / 7.72 | 8.33 / 8.27 | 68.6 / 68.5 |
| 22 | real | 353.17 / 353.68 | 128.55 / 128.89 | 89.14 / 87.38 | 71.5 / 71.4 |
| 22 | return | 81.47 / 81.79 | 40.74 / 34.75 | 32.34 / 27.96 | 103.1 / 103.1 |
| 22 | split | 92.02 / 92.04 | 52.93 / 38.91 | 43.62 / 31.97 | 99.4 / 99.4 |
| 22 | three | 114.40 / 113.96 | 61.76 / 58.92 | 53.19 / 40.73 | 115.4 / 115.4 |
| 22 | triple | 14.55 / 14.47 | 10.90 / 11.09 | 18.24 / 18.63 | 68.3 / 68.6 |
| 24 | chain | 67.94 / 67.09 | 33.96 / 33.28 | 32.58 / 32.25 | 263.1 / 263.9 |
| 24 | pairs | 68.91 / 67.20 | 28.02 / 27.90 | 26.34 / 26.65 | 261.3 / 260.7 |

## Randomized recheck

The 22-wire split improved by 26% at four workers and 27% at eight in the main sweep. The 24-wire growing chain and pair retain their earlier memory savings with little change in timing. The four-worker offset median increased from 11.24 to 13.75 ms, with two slow observations out of four. For a longer check, we shuffled fixture, pool size and build order over [12 more rounds](split-workers-recheck.csv). Each cell gives median milliseconds before / after. The count shows how often the new version was faster in the same round.

| 22-wire fixture | 4 workers (ms) | Faster | 8 workers (ms) | Faster |
|---|---:|---:|---:|---:|
| split | 54.41 / 47.16 | 12/12 | 44.26 / 32.43 | 12/12 |
| three | 62.67 / 56.34 | 12/12 | 54.28 / 41.73 | 12/12 |
| return | 41.83 / 35.61 | 12/12 | 33.04 / 28.14 | 12/12 |
| offset | 11.49 / 11.68 | 3/12 | 15.18 / 15.33 | 5/12 |
| triple | 11.89 / 11.80 | 6/12 | 18.54 / 19.39 | 5/12 |
| pairs | 8.44 / 8.37 | 7/12 | 8.74 / 8.78 | 6/12 |
| mixed | 136.49 / 147.11 | 6/12 | 101.90 / 101.97 | 7/12 |

The four-worker split time varied from 38.3 to 48.6 ms, still below the previous 53.5–55.3 ms throughout. It improved by 13% in the longer comparison, and the eight-worker split improved by 27%. The repeated Toffoli fixture (three) improved in all rounds at both pool sizes. The large four-worker offset difference shrank to 0.19 ms. The four-worker mixed median rose by 7.8%, though the candidate was faster in six of twelve paired rounds. The median paired difference was +1.01 ms. The two separate medians are sensitive to the spread of roughly 130–169 ms on this host. A single mixed trace recorded no large successful splits. The eight-worker mixed medians differed by 0.07 ms. These results support gains specifically for repeated joins and splits. Small effects on the other circuits remain uncertain.

## Tight budgets and wire positions

The [budget comparison](split-workers-bounded.csv) uses the same 22-wire two-tree fixture with eight extra operations. Fresh permits a new remainder, tight requires in-place compaction and reuse of the existing capacity. Before / after gives median time and maximum peak over five alternating rounds.

| Circuit | Policy | 4 workers (ms) | Peak (MiB) |
|---|---|---:|---:|
| CX | fresh | 54.64 / 39.82 | 99.2 / 99.1 |
| CX | tight | 47.34 / 42.71 | 67.1 / 67.1 |
| CZ | fresh | 46.80 / 31.42 | 99.1 / 99.1 |
| CZ | tight | 41.33 / 34.54 | 67.1 / 67.1 |
| Toffoli | fresh | 61.07 / 50.81 | 115.2 / 115.2 |
| Toffoli | tight | 57.55 / 57.13 | 67.1 / 67.1 |

The tight Toffoli changed little at four workers. Neither the parallel fresh two-input product nor the fresh transfer applies to its repeated three-input joins and in-place compactions. This is a useful target for profiling before extending the code. At 18 wires in the [position sweep](split-workers-positions.csv), the four-worker median over three detached states and four rounds improved at every tight position. For fresh storage, bit 0 increased from 0.718 to 0.732 ms and bits 2, 9 and 17 improved. These timings are small relative to variation across runs.

## Agreement and replay

For each build and worker count the main comparison matched 105,644,032 complex amplitude lookups and 27,648 seeded shots by SHA-256 across 36 fixtures. The hashes and maximum group sizes agree with the saved direct-write results. The independent fixture checks three slices across two chains. The other fixtures use every address. Each uses 256 shots for each of three seeds (42, 159, 1027). The [position sweep](split-workers-positions.csv) checks 72 combinations of width, wire position, detached state and budget, for one and four workers. The [rejoin sweep](split-workers-bounded.csv) checks 28 circuits at tight and unrestricted budgets, along with the rejection site for a one-byte-short allowance. The [three-worker H₂ check](split-workers-h2.csv) covers 371,712 complex amplitudes by digest and 18 final energies against the saved values. This small workload is below the parallel threshold.

All 423 core release tests passed. New unit tests compare every output bit and allocation address after fresh pair construction and row extraction, across low and high wire positions, both sides and three scales. The bitmap test covers empty, signed-zero, subnormal, sparse and dense inputs, including the last block and the 16/17 boundary. The WebAssembly library compiled and retains sequential execution. Browser execution was outside the check. Clippy completed with the same 18 warnings. No new unsafe code was needed.

Create a separate source copy including benchmark files, with its own Cargo target directory. Apply the [baseline patch](split-workers-baseline.patch) there to reproduce the direct-write source. Build one group_growth worker per source tree. The [previous comparison](direct-rows.md#checks-and-replay) describes the additional patch for the clearing build. The index-only patch applies on top of the direct-write source. The stage patch applies to all three builds independently of the other patches. Use separate output directories named for the builds, since the [profile driver](profile_split_stages.py) uses the parent directory name as a label.

```sh
b=docs/benchmarks/dense-crossover
# Run once per source tree with a different output directory.
python3 "$b/compare_group_growth.py" build /tmp/shared
python3 "$b/compare_group_growth.py" /tmp/direct/worker /tmp/shared/worker
python3 "$b/profile_split_stages.py" --isolate /tmp/clearing/worker /tmp/direct/worker /tmp/restored/worker
python3 "$b/profile_split_stages.py" /tmp/profile-clearing/worker /tmp/profile/worker /tmp/profile-final/worker
python3 "$b/profile_split_stages.py" --recheck /tmp/direct/worker /tmp/shared/worker
```

For the two auxiliary checks, use compare_release.py --positions with the release_position workers, and compare_prefix.py with the rejoin_capacity workers. The [transfer notes](tensor-transfer.md) and [rejoin notes](rejoin-capacity.md) include their build instructions.
