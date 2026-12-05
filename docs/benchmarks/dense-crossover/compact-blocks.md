# Skipping unchanged blocks during a budget-limited split

The [full transfer comparison](compact-halves.md) measures parallel compaction when the sparse mask is unavailable. Apply its baseline patch first to replay the preceding results.

December 5, 2026. The [previous worker comparison](split-workers.md) found a gap between unrestricted and tight-memory Toffoli circuits. With the tight allowance, detaching a wire moves its surviving row to the front of the existing vector. After each pair of Toffoli gates the fixture detaches two wires in succession. Each transfer copies alternating entries and multiplies them by √2.

## Reusing the block scan

The [split check](../../../crates/quantsim_core/src/core/grouped/split.rs) already scans 64 blocks for numerical nonzeros. When a tight budget requires an in-place copy, the same scan now records a second 64-bit mask. A block in this mask is set if either component of any amplitude has a nonzero bit pattern, including negative zero. Finding a numerical nonzero sets both bits and finishes that block. A numerically empty block is scanned to the end, so it can distinguish the signs without rereading the array. Both masks use the existing limit of 16 occupied blocks. An unusable transfer mask leaves the numerical mask intact. Unrestricted transfers omit sign tracking. No amplitude buffer is added, and the allocation and budget rules stay unchanged.

With B amplitudes per block, a selected row of half the vector needs 32 destination blocks. For a removed bit of weight m and selected side s ∈ {0,m}, destination i reads 2i − (i mod m) + s. If m ≥ B, an aligned destination block reads one aligned source block. If m < B, the source lies within the two consecutive blocks starting at twice the destination block number. Testing the first and last source block therefore covers every read. The blocks are processed in ascending order. Since the source index is at least i, an earlier destination cannot invalidate a later read or its mask.

| Source blocks | Destination before copy | Action for a finite positive scale |
|---|---|---|
| Any bit set | Any | Copy the selected entries with the original scale |
| Positive zeros | Any bit set | Clear the destination block to positive zero |
| Positive zeros | Positive zeros | Leave the block untouched |

Without a usable mask or a finite positive scale, compaction processes the entire row. This is exact at the level of both f64 components. It preserves the existing pivot, separability check and factor order. The map is rebuilt for the next split because its values and positions can change. WebAssembly uses the same rule with its sequential scan.

## How much work disappears?

The [untimed trace](compact-blocks-maps.csv) records the mask, side, scale and selected blocks for each transfer. For the 22-wire Toffoli case, only blocks 0 and 63 contain nonzero bits during each of the eight scaled transfers. Only two destination blocks need a copy. Of the 192 MiB of scaled output writes across four pairs of 32 and 16 MiB remainders, 12 MiB remain. The other 180 MiB (93.75%) are already positive zero. This counts logical writes. Cache traffic and the preceding scan are separate costs. The initial unscaled splits already needed only truncation. Repeated CX has the same two-block pattern. Repeated CZ has enough signed zeros to require the full transfer.

A [seven-round pilot](compact-blocks-pilot.csv) tried [recursive disjoint copies](compact-blocks-recursive.patch) and [one shared mask including sign bits](compact-blocks-signed.patch). At 22 wires and eight workers the recursive method reduced Toffoli from 43.64 to 38.07 ms. The shared mask reached 33.37 ms, but caused CZ to lose numerical sparsity and take 33.95 vs 32.40 ms. At 18 wires and eight workers CZ rose from 3.18 to 3.81 ms. Separate masks preserve the original numerical check. The pilot used unverified timings. The final results below include independent output checks against the preceding implementation.

## Complete evolution

Each row gives before / after in milliseconds for the 22-wire two-tree circuits with eight extra gates. Fresh permits a new allocation, tight reuses existing capacity. The tight allowance is 67,174,400 bytes (64 MiB of amplitudes plus 64 KiB of live inputs at the first join). Peak process RSS includes other storage. Five alternating fresh-process measurements on an Apple M1 Max, medians for evolution and maximum RSS across worker counts and rounds. Construction, export and sampling are outside the timer. [All 28 fixtures and budgets](compact-blocks-budget.csv)

| Circuit | Policy | 1 worker (ms) | 4 workers (ms) | 8 workers (ms) | Peak (MiB) |
|---|---|---:|---:|---:|---:|
| CX | fresh | 92.62 / 92.23 | 40.40 / 47.56 | 32.92 / 32.88 | 99.4 / 99.3 |
| CX | tight | 96.74 / 89.81 | 41.74 / 40.59 | 34.33 / 27.85 | 67.3 / 67.3 |
| CZ | fresh | 53.36 / 53.36 | 31.37 / 31.10 | 28.43 / 28.56 | 99.4 / 99.3 |
| CZ | tight | 58.04 / 58.68 | 35.32 / 34.84 | 32.43 / 32.71 | 67.3 / 67.2 |
| Toffoli | fresh | 115.78 / 115.10 | 50.19 / 59.04 | 41.72 / 41.50 | 115.4 / 115.4 |
| Toffoli | tight | 109.98 / 101.22 | 57.35 / 47.59 | 43.67 / 33.21 | 67.4 / 67.3 |

## Profile and randomized recheck

The [instrumented measurements](compact-blocks-stages.csv) sum stages across operations on groups of at least 18 wires. Both the matrix updates and the CZ phase update are instrumented. The transfer includes compaction or creation of a fresh remainder. Split check includes finding coverage, checking proportionality, bookkeeping and diagnostic logging, excluding the separately timed transfer. Join covers allocation, population and metadata. Apply covers gate execution and the split precheck. Six shuffled rounds per configuration, seed 311. Medians of these sums need not add to the median total. The table shows tight budgets. Both policies are in the raw data.

| Circuit | Workers | Join (ms) | Apply (ms) | Split check (ms) | Transfer (ms) | Total (ms) |
|---|---:|---:|---:|---:|---:|---:|
| CX | 1 | 20.43 / 20.53 | 54.37 / 54.25 | 14.77 / 14.71 | 6.82 / 0.46 | 96.61 / 90.10 |
| CX | 4 | 10.13 / 10.16 | 15.00 / 14.69 | 11.95 / 12.50 | 7.06 / 0.48 | 44.56 / 38.46 |
| CX | 8 | 9.08 / 9.07 | 8.62 / 8.48 | 9.72 / 9.56 | 7.25 / 0.49 | 34.74 / 27.95 |
| CZ | 1 | 20.39 / 20.45 | 14.54 / 14.67 | 14.96 / 14.98 | 8.47 / 9.21 | 58.54 / 59.42 |
| CZ | 4 | 10.13 / 10.40 | 6.08 / 6.14 | 13.84 / 13.84 | 8.71 / 9.45 | 38.83 / 39.71 |
| CZ | 8 | 8.97 / 9.11 | 4.15 / 4.07 | 10.02 / 9.95 | 8.98 / 9.65 | 32.38 / 33.13 |
| Toffoli | 1 | 18.83 / 18.73 | 65.03 / 64.57 | 17.11 / 17.17 | 10.25 / 0.70 | 111.37 / 101.33 |
| Toffoli | 4 | 11.56 / 11.69 | 18.38 / 18.39 | 13.77 / 13.81 | 10.55 / 0.75 | 54.61 / 44.83 |
| Toffoli | 8 | 10.57 / 10.45 | 11.13 / 10.92 | 11.40 / 11.08 | 10.90 / 0.75 | 44.11 / 33.37 |

The transfer stage accounts for nearly all of the gain. Tight Toffoli at four workers went from 10.55 to 0.75 ms in the transfer. At eight workers it went from 10.90 to 0.75 ms. Join, gate application and split check each stayed within 0.4 ms of their earlier medians at eight workers. Tight CX shows the same pattern. CZ needs the full copy and its transfer took roughly 0.7 ms longer in these instrumented builds. The timings and the traced write counts are consistent with avoiding writes of positive zeros.

The [randomized recheck](compact-blocks-recheck.csv) shuffles worker counts, circuits, policies and uninstrumented builds across 12 fresh-process rounds. The table shows the tight policy. Faster rounds compare the two builds within each round. Raw observations include the unrestricted policy.

| Circuit | Workers | Before (ms) | After (ms) | Change | Faster rounds |
|---|---:|---:|---:|---:|---:|
| CX | 1 | 97.02 | 90.46 | -6.8% | 12/12 |
| CX | 4 | 47.02 | 40.45 | -14.0% | 12/12 |
| CX | 8 | 34.46 | 27.85 | -19.2% | 12/12 |
| CZ | 1 | 58.39 | 59.15 | +1.3% | 0/12 |
| CZ | 4 | 40.59 | 35.82 | -11.8% | 4/12 |
| CZ | 8 | 32.32 | 32.71 | +1.2% | 1/12 |
| Toffoli | 1 | 111.89 | 102.03 | -8.8% | 12/12 |
| Toffoli | 4 | 54.06 | 47.56 | -12.0% | 12/12 |
| Toffoli | 8 | 43.62 | 33.35 | -23.6% | 12/12 |

The candidate was faster in all twelve tight CX and Toffoli rounds at every pool size. The eight-worker Toffoli improvement of 10.27 ms (23.6%) closely matches the measured transfer saving. At four workers it saved 6.50 ms (12.0%), and on one worker 9.86 ms (8.8%). The gains use the same 67 MiB peak. The unrestricted four-worker CX and Toffoli slowdowns in the first comparison did not repeat in the longer check. Their respective unrestricted medians were 47.46 / 47.24 ms and 51.25 / 50.42 ms. Four-worker times were variable in both builds.

CZ has a small cost with no block skipping. At one and eight workers its medians increased by 1.3% and 1.2%. At four workers the median was lower but the candidate was faster in only four paired rounds. The median paired difference was +0.77 ms at four workers. A consistent advantage for that case is unproven. The stage profile shows that the full transfer still costs about 9 ms. A useful follow-up is to examine whether larger regions have repeated zero signs that can be preserved with fewer reads. No signed-zero approximation is used here.

## Verification and replay

* The native budget comparison checks every amplitude and 256 ordered shots (seed 42) for each of 28 cases, totaling 19,972,096 complex amplitudes and 7,168 shots per build, worker count and allowance. The candidate and baseline have identical bytes in all accepted runs, and a one-byte-short budget fails at the expected gate. The combined digest matches the preceding comparison.
* The [wire-position comparison](compact-blocks-positions.csv) covers 72 configurations across 12, 16 and 18 wires, four positions, three detached states and two allowances, at one and four workers. The digest of every amplitude and shot agrees across builds, and both allowances give the same outputs.
* The [36 unrestricted controls](compact-blocks-controls.csv) match the preceding hashes and maximum group sizes. They cover 105,644,032 complex lookups and 27,648 shots per build and pool size. The independent chains use three address slices. The other fixtures cover every address. The 24-wire chain and pair again use about 264 and 261 MiB at eight workers. On the 22-wire mixed control four-worker median time increased from 134.43 to 140.28 ms, and the eight-worker median decreased from 103.12 to 101.51 ms. These runs use the existing numerical check without tracking the signs for compaction. The four timing rounds provide limited evidence about small changes on these controls.
* The WebAssembly comparison runs the same 28 budgeted fixtures in Node. The portable builds match bit for bit. Across native Rust and WebAssembly the numerical amplitudes and ordered shots agree. Four CZ cases differ only in zero signs on 6,642 amplitudes, matching the [earlier per-case counts](rejoin-platforms.csv). These checks do not exercise the editor. The [three-worker H₂ check](compact-blocks-h2.csv) reproduces all 371,712 amplitudes by digest and all 18 final energies. This is an unrestricted regression check.
* All 426 native release core tests passed. New tests distinguish numeric and sign-sensitive masks at the 16/17 boundary and compare sparse transfers against an independent scalar filter at every wire and both orientations across three widths. They check signed zeros, subnormals, unit and nonunit scales, a negative scale that forces a full transfer, and retention of the allocation and capacity. A four-worker test checks the parallel threshold and both sides of the block-width boundary. Clippy completed with the same 18 warnings. No new unsafe code was needed.

Use two copies of the current source, each with its own Cargo target directory. Apply the [baseline patch](compact-blocks-baseline.patch) in the first copy. Build rejoin_capacity.rs and wasm_rejoin.rs in both trees using the [existing commands](rejoin-capacity.md#correctness-and-replay). The [stage driver](profile_tight_transfers.py) names builds by the parent directories of the worker binaries. For the profile, apply the [earlier instrumentation](split-workers-profile.patch) to a copy of the baseline and the [updated instrumentation](compact-blocks-profile.patch) to a copy of the current source. Apply the [phase timer](compact-blocks-phase.patch) to both, then rebuild both rejoin_capacity workers. The maps mode runs separate untimed processes. The pilot mode accepts the baseline and exploratory builds generated by applying each pilot patch separately on top of the baseline.

```sh
b=docs/benchmarks/dense-crossover
python3 "$b/compare_prefix.py" /tmp/base/worker /tmp/final/worker --workers 1 4 8
python3 "$b/profile_tight_transfers.py" recheck /tmp/base/worker /tmp/final/worker
python3 "$b/profile_tight_transfers.py" stages /tmp/profile/worker /tmp/profiled/worker
python3 "$b/profile_tight_transfers.py" maps /tmp/profiled/worker
node "$b/compare_rejoin_web.cjs" /tmp/base/worker.wasm /tmp/final/worker.wasm --prefix /tmp/final/worker
```
