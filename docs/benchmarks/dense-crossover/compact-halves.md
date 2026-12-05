# Compacting a selected row in disjoint halves

The subsequent [consecutive split comparison](projected-coverage.md) reduces repeated scans of the retained row. Apply its baseline patch before replaying this experiment on the updated source.

December 5, 2026. The [sparse compaction change](compact-blocks.md) skipped writes of unchanged positive zeros on repeated CX and Toffoli circuits. The tight CZ circuit still copied the entire selected row. We tested whether blocks with negative zeros could also be skipped and whether the copy could be parallelized within the existing allocation.

## Can CZ skip blocks?

The [diagnostic](compact-halves-trace.patch) compares both f64 components of every destination entry with the proposed scaled source before changing the vector. In the four repeated 22-wire CZ transfers, only the first and last of 64 input blocks contain any numerical nonzeros. All 64 blocks contain nonzero bit patterns. Every one of the 32 destination blocks changes and none has a constant result. Of 2,097,152 destination entries, 1,049,605 or 1,310,726 differ in their bits. A less conservative test for unchanged whole blocks cannot skip these writes. In the corresponding Toffoli transfers, 30 of 32 blocks already contain the required bits. [Complete counts and masks](compact-halves-trace.csv)

## Safe partition of a full transfer

The [implementation](../../../crates/quantsim_core/src/core/grouped/split.rs) keeps the exact sparse map when available. For a full transfer of N input entries with a removed bit of weight m < N/2, the first N/4 outputs depend only on the first N/2 inputs. Compact that half first, leaving its second quarter free. The remaining N/4 outputs depend only on the upper half, with the same relative bit position and side. Workers read from the upper half and write to the vacated quarter. The two slices are disjoint. Recursing on the lower half terminates when the work falls below the existing threshold or the removed bit selects an entire half. In the latter case, workers scale the lower half in place or copy and scale from the upper half. Unit scale on the lower half requires no writes.

This uses safe slice operations and no additional amplitude storage. Each output is written at most once, with the original scale and order. The sparse optimization remains independent of the hardware. Distributing a full transfer requires at least four native workers and 262,144 output amplitudes. WebAssembly and smaller cases stay sequential. The scalar loop for a removed low bit now directly indexes every other entry. The allocation is truncated only when the compaction finishes.

## Workloads and peak memory

The [worker](rejoin_capacity.rs) adds a fully populated CZ fixture. It rotates each ordinary leaf with Rx or Ry before constructing two trees, preserving H preparation on the released leaf and both roots. Each final amplitude is checked to be nonzero during export. The original CX, CZ and Toffoli fixtures remain unchanged. The 22-wire tight limit admits a 64 MiB output plus 64 KiB of live inputs at the first join. A fresh allocation is allowed in the unrestricted policy. The measured process RSS also includes metadata, executable pages and the worker pool.

In each cell before / after compares the preceding implementation with the disjoint transfers. All four 22-wire circuits have eight additional operations. Times are medians of five alternating fresh-process rounds on an Apple M1 Max, with the public grouped solver timed after circuit construction. Verification and export are outside the timed runs. Peak RSS is the maximum across timing rounds and worker counts. [Raw measurements](compact-halves-budget.csv) include the 28 earlier cases and four populated cases at 16, 18, 20 and 22 wires.

| Circuit | Policy | 1 worker (ms) | 4 workers (ms) | 8 workers (ms) | Peak (MiB) |
|---|---|---:|---:|---:|---:|
| CX | fresh | 93.19 / 92.66 | 46.99 / 39.67 | 32.46 / 32.55 | 99.4 / 99.4 |
| CX | tight | 90.01 / 90.06 | 40.75 / 35.10 | 27.71 / 28.00 | 67.3 / 67.4 |
| CZ | fresh | 53.55 / 53.60 | 39.65 / 38.23 | 28.21 / 28.08 | 99.3 / 99.4 |
| CZ | tight | 59.50 / 57.50 | 40.79 / 37.56 | 32.44 / 26.97 | 67.3 / 67.4 |
| Toffoli | fresh | 115.60 / 115.89 | 59.41 / 57.95 | 41.84 / 41.30 | 115.4 / 115.4 |
| Toffoli | tight | 101.57 / 101.59 | 47.60 / 46.78 | 32.99 / 32.75 | 67.4 / 67.4 |
| Rotated CZ | fresh | 53.77 / 53.64 | 35.97 / 34.83 | 24.49 / 24.80 | 99.4 / 99.5 |
| Rotated CZ | tight | 59.75 / 57.83 | 35.91 / 34.72 | 29.31 / 23.87 | 67.4 / 67.4 |

## Randomized comparison

A separate [12-round recheck](compact-halves-recheck.csv) shuffles circuit, worker count, allowance and build order with seed 311. These medians are for tight budgets. Faster counts compare both builds within the same round. Unrestricted timings are included in the raw data.

| Circuit | Workers | Before (ms) | After (ms) | Change | Faster rounds |
|---|---:|---:|---:|---:|---:|
| CX | 1 | 90.88 | 91.08 | +0.2% | 4/12 |
| CX | 4 | 40.57 | 39.38 | -2.9% | 10/12 |
| CX | 8 | 27.70 | 27.56 | -0.5% | 7/12 |
| CZ | 1 | 59.74 | 57.73 | -3.4% | 12/12 |
| CZ | 4 | 40.13 | 37.37 | -6.9% | 9/12 |
| CZ | 8 | 33.06 | 27.09 | -18.1% | 12/12 |
| Toffoli | 1 | 102.94 | 102.63 | -0.3% | 8/12 |
| Toffoli | 4 | 47.98 | 46.94 | -2.2% | 8/12 |
| Toffoli | 8 | 33.56 | 33.21 | -1.0% | 9/12 |
| Rotated CZ | 1 | 60.18 | 58.20 | -3.3% | 11/12 |
| Rotated CZ | 4 | 37.70 | 32.39 | -14.1% | 12/12 |
| Rotated CZ | 8 | 29.30 | 23.47 | -19.9% | 11/12 |

At eight workers, tight CZ improved by 18.1% and fully populated CZ by 19.9%. Each improved at one and four workers as well. The four-worker medians varied across rounds. The populated circuit improved in all twelve four-worker rounds and eleven of twelve eight-worker rounds. The original CZ improved in nine of twelve four-worker rounds and all twelve eight-worker rounds. The tight policy retained its peak near 67 MiB for both circuits, about 32 MiB below fresh. With eight workers the results now fall slightly below the corresponding unrestricted medians of 28.42 and 25.06 ms, respectively. Those unrestricted modes use a different storage path.

The earlier sparse transfer remains useful. Tight CX and Toffoli stay near their preceding times, with changes of −0.5% and −1.0% at eight workers. One-worker tight CX increased by 0.2%. On the unrestricted four-worker CX control the first five rounds favored the candidate and the twelve-round medians were 43.97 / 46.60 ms, with six wins in paired rounds. These controls do not establish a general improvement in unrestricted evolution.

## Transfer profile

[Stage observations](compact-halves-stages.csv) use timers for joins, matrix or phase updates, split checks and transfers, on groups with at least 18 wires. Transfer covers compaction of the surviving row or allocation of a fresh one. The check includes finding the pivot, testing separability, bookkeeping and diagnostic logging, excluding the transfer. Six rounds shuffle all cases and builds, seed 311. The table shows tight budgets. Median stage sums can differ from the median total. These builds are separate from the timed production comparison.

| Circuit | Workers | Join (ms) | Apply (ms) | Split check (ms) | Transfer (ms) | Total (ms) |
|---|---:|---:|---:|---:|---:|---:|
| CX | 1 | 20.50 / 20.46 | 54.90 / 55.03 | 14.74 / 14.75 | 0.46 / 0.34 | 90.86 / 90.76 |
| CX | 4 | 10.15 / 9.61 | 14.93 / 14.76 | 13.44 / 13.29 | 0.47 / 0.35 | 39.39 / 38.28 |
| CX | 8 | 9.16 / 9.15 | 8.47 / 8.42 | 9.57 / 9.48 | 0.47 / 0.36 | 27.88 / 27.70 |
| CZ | 1 | 20.51 / 20.59 | 14.76 / 14.72 | 15.04 / 15.04 | 9.19 / 7.57 | 59.66 / 58.08 |
| CZ | 4 | 10.08 / 9.48 | 6.00 / 6.09 | 14.01 / 14.18 | 9.31 / 6.26 | 39.45 / 36.38 |
| CZ | 8 | 9.18 / 8.96 | 4.04 / 4.06 | 9.95 / 9.84 | 9.63 / 3.83 | 33.02 / 26.97 |
| Toffoli | 1 | 19.06 / 18.90 | 65.41 / 65.38 | 17.22 / 17.18 | 0.69 / 0.50 | 102.61 / 102.10 |
| Toffoli | 4 | 11.96 / 11.22 | 18.23 / 18.54 | 14.95 / 15.17 | 0.71 / 0.55 | 46.51 / 45.78 |
| Toffoli | 8 | 10.51 / 10.52 | 11.01 / 11.03 | 11.28 / 11.17 | 0.72 / 0.55 | 33.49 / 33.33 |
| Rotated CZ | 1 | 20.61 / 20.38 | 14.79 / 14.85 | 14.07 / 14.09 | 9.15 / 7.51 | 60.24 / 58.44 |
| Rotated CZ | 4 | 10.12 / 9.30 | 6.55 / 6.79 | 7.83 / 9.84 | 9.49 / 6.03 | 34.79 / 33.36 |
| Rotated CZ | 8 | 8.78 / 8.98 | 4.25 / 4.30 | 5.89 / 5.80 | 9.59 / 3.85 | 29.27 / 23.78 |

Changing the full transfer is responsible for most of the gain. At eight workers the transfer in the original tight CZ case fell from 9.63 to 3.83 ms. In the populated case it fell from 9.59 to 3.85 ms. The gate, split check and join costs each stayed within 0.22 ms of their prior eight-worker medians. The one-worker transfer also improved by about 1.6 ms with direct indexing of alternating entries. The sparse CX and Toffoli transfers still take less than a millisecond. On the 22-wire cases the remaining larger costs are the join and the split check, with gate application also significant for Toffoli.

## Verification and replay

The native budget comparison checks 25,542,656 amplitudes and 8,192 shots at seed 42 per build, allowance and worker count. Every accepted case has byte-identical outputs, and a one-byte-short limit fails at the expected gate. For the rotated fixtures the worker also checks every amplitude is nonzero and the final maximum group size is one wire below the full width. The [position controls](compact-halves-positions.csv) compare one and four workers over 72 combinations of widths, local bit positions, detached states and allowances. The [three-worker H₂ sweep](compact-halves-h2.csv) checks all 371,712 amplitudes by digest and 18 final energies against the saved values. These small chemistry circuits provide an independent regression check.

The 427 core release tests passed. The new differential test checks both row orientations and seven positions at 18, 19 and 20 wires with three and four workers. It includes signed zeros, subnormals, unit and √2 scales, and checks the size, address and capacity of the resulting vector. The scalar reference uses a filter over physical addresses. Clippy completed with the existing 18 warnings. The new kernel uses no unsafe code.

The WebAssembly adapter in Node verified all 32 fixtures, including the four populated controls with no zero amplitudes. The portable builds agree bit for bit on all amplitudes and shots, and reject the short allowance at the expected operation. Native and portable values agree numerically and shots are identical. There are differences in the sign of an exactly zero component across platforms, including within nonzero complex amplitudes. The original 28 fixtures still account for 6,642 such amplitudes. The four populated fixtures account for another 395,264. Within each platform the pre-change and post-change bytes match, so these differences predate the compaction change. [Per-case counts and digests](compact-halves-checks.txt) include the native comparison and both portable runs. Browser UI execution was outside this check.

Apply the [baseline patch](compact-halves-baseline.patch) in a separate copy with the current benchmark files and its own Cargo target directory. Build native rejoin_capacity.rs and portable wasm_rejoin.rs workers in both trees using the [existing commands](rejoin-capacity.md#correctness-and-replay). For stage timings use separate copies with the [matrix and transfer timers](compact-halves-profile.patch) and [phase timer](compact-blocks-phase.patch) applied to both builds. For the bit-pattern trace apply the diagnostic patch to the baseline only, rebuild the native worker and run it for each of zero, plus and three at 22 wires, eight extra gates and the tight allowance. The trace goes to standard error. The profile driver labels builds by their worker directory names.

```sh
b=docs/benchmarks/dense-crossover
python3 "$b/compare_prefix.py" /tmp/before/worker /tmp/final/worker --workers 1 4 8 --rotated
python3 "$b/profile_tight_transfers.py" recheck /tmp/before/worker /tmp/final/worker --rotated
python3 "$b/profile_tight_transfers.py" stages /tmp/profile/worker /tmp/profiled/worker --rotated
node "$b/compare_rejoin_web.cjs" /tmp/before/worker.wasm /tmp/final/worker.wasm --prefix /tmp/final/worker
node "$b/compare_rejoin_web.cjs" /tmp/before/worker.wasm /tmp/final/worker.wasm --rotated /tmp/final/worker
```
