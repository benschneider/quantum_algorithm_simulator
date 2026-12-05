# Writing tensor products directly into a growing allocation

The [split and join comparison](split-workers.md) investigates the four-worker repeated-split slowdown. Apply its baseline patch first to replay the preceding results.

December 5, 2026. The [previous group-growth comparison](group-growth.md) reduced peak memory on a 24-wire pair circuit but took 11% longer with eight workers. This experiment keeps the allocation policy fixed and changes how workers initialize the new entries. The same method handles a growing input on either side of the product.

## Why the input position matters

After reserving space, the previous implementation cleared every new entry, then overwrote it with a product. The final pair join grows from 64 to 256 MiB. Clearing the extra 192 MiB was a sequential step. The chain instead grows from 128 to 256 MiB in its final join. [Parallelizing the clear alone](direct-rows-clear.csv) gave mixed results. In that five-round pilot the 24-wire pair took 42.04 → 35.39 ms at four workers and 32.73 → 32.92 ms at eight. The new implementation removes the clearing pass. Across the 20-, 22- and 24-wire pair joins this eliminates 12 + 48 + 192 = 252 MiB of explicit zero writes. Actual memory traffic depends on the allocator, virtual memory and caches.

The [kernel](../../../crates/quantsim_core/src/core/grouped/rejoin.rs) operates on two inputs, with a retained vector at least twice as long as the other and space already reserved for the full product. It uses the existing parallel threshold of 262,144 outputs and at least four native workers. Growth without a budget retains its separate 19-wire threshold. Smaller shapes, more than two inputs, smaller pools and WebAssembly keep the prior path. Explicit budgets may use the kernel when a retained allocation already fits. The kernel does not make any new reservation.

Each output at index i has exactly the ordered value (1 × low[i mod L]) × high[⌊i/L⌋], where L is the length of the low input. This is also the formula used for a fresh allocation. The leading complex multiplication preserves signed zeros.

* When the retained input supplies the high bits, the current n entries will expand into n rows of L values each. The unused suffix starts at row n/L. Workers read the high inputs for those rows and write the complete suffix. Once they finish, the original overlapping expansion handles the first n/L high inputs entirely within the initialized prefix.
* When the retained input supplies the low bits, every row needs that prefix. Workers write any rows after the first two, then use each input once to write corresponding entries in both first rows. The read and both writes belong to the same worker.

The code temporarily splits one allocation into an initialized prefix and a disjoint suffix of potentially uninitialized entries. It asserts the product length and capacity, never reads the suffix before writing, and sets the vector length only after all workers have returned. If a worker panics the vector still exposes only the initialized prefix. These two operations use explicit unsafe blocks. Each individual product and all index operations use ordinary checked slices.

## Matched runtime and peak memory

Cells list **fresh allocation / growth with clearing / growth with direct writes**. The original build still supports the pre-existing budgeted reuse. On the Apple M1 Max, each observation is one public grouped evolution in a fresh process. The timer includes joins, gates and worker startup, with fixture construction and readout outside the timer. Peak RSS is recorded immediately after evolution. Six timed rounds cover all permutations of build order. Circuit and worker order also alternate. Times are medians and peak memory is the largest observation. The separate first round checks outputs. [All observations](direct-rows.csv) cover 36 fixtures at one, four and eight workers.

| Wires per group | Circuit | 1 worker (ms) | 4 workers (ms) | 8 workers (ms) | Peak at 8 (MiB) |
|---:|---|---:|---:|---:|---:|
| 18 | chain | 1.30 / 1.31 / 1.30 | 1.12 / 1.16 / 1.12 | 1.45 / 1.48 / 1.46 | 10.9 / 11.0 / 10.9 |
| 18 | pairs | 1.07 / 1.06 / 1.06 | 0.83 / 0.91 / 0.84 | 1.06 / 1.14 / 1.04 | 8.2 / 8.3 / 8.2 |
| 19 | chain | 2.60 / 2.33 / 2.33 | 1.89 / 1.69 / 1.54 | 2.28 / 2.13 / 2.02 | 19.0 / 15.0 / 14.9 |
| 20 | chain | 5.08 / 4.42 / 4.45 | 3.52 / 3.05 / 2.47 | 4.05 / 3.17 / 3.10 | 35.0 / 23.0 / 23.0 |
| 20 | pairs | 3.99 / 3.74 / 3.73 | 2.50 / 2.74 / 2.25 | 2.76 / 2.95 / 2.70 | 24.4 / 20.4 / 20.4 |
| 22 | balanced | 9.97 / 9.92 / 10.02 | 7.31 / 6.88 / 7.30 | 6.97 / 6.84 / 6.74 | 67.3 / 67.4 / 67.3 |
| 22 | chain | 19.84 / 16.97 / 17.01 | 13.69 / 11.91 / 8.49 | 14.48 / 9.97 / 9.32 | 131.1 / 71.2 / 71.2 |
| 22 | independent | 34.83 / 33.20 / 33.37 | 25.65 / 23.75 / 17.52 | 24.35 / 19.98 / 19.14 | 199.4 / 139.2 / 139.2 |
| 22 | mixed | 426.38 / 425.97 / 423.52 | 164.08 / 141.24 / 153.20 | 105.76 / 102.24 / 102.26 | 131.5 / 71.3 / 71.5 |
| 22 | offset | 16.45 / 16.37 / 16.62 | 11.40 / 11.22 / 11.31 | 15.23 / 15.49 / 15.68 | 75.1 / 75.3 / 75.1 |
| 22 | pairs | 17.63 / 15.58 / 15.94 | 9.26 / 10.37 / 7.76 | 9.55 / 8.89 / 8.74 | 88.7 / 68.6 / 68.6 |
| 22 | real | 357.48 / 352.02 / 355.42 | 125.24 / 131.88 / 128.56 | 92.54 / 88.59 / 87.36 | 131.3 / 71.5 / 71.5 |
| 22 | return | 83.61 / 82.10 / 82.25 | 41.91 / 42.72 / 41.22 | 35.27 / 32.79 / 32.81 | 131.4 / 103.2 / 103.4 |
| 22 | split | 91.49 / 91.81 / 91.26 | 53.32 / 50.84 / 53.04 | 43.32 / 44.05 / 44.29 | 99.2 / 99.3 / 99.3 |
| 22 | three | 114.78 / 114.13 / 114.24 | 60.77 / 60.29 / 60.40 | 53.46 / 53.56 / 53.36 | 115.3 / 115.4 / 115.4 |
| 22 | triple | 16.12 / 14.53 / 14.60 | 14.28 / 11.48 / 11.32 | 26.73 / 18.19 / 17.88 | 88.5 / 68.3 / 68.5 |
| 24 | chain | 80.36 / 67.19 / 66.57 | 51.26 / 41.28 / 33.74 | 45.81 / 35.23 / 32.64 | 515.8 / 263.9 / 263.8 |
| 24 | pairs | 73.26 / 65.65 / 65.35 | 36.84 / 39.53 / 29.90 | 28.45 / 31.77 / 26.86 | 345.4 / 261.4 / 261.3 |

At 24 wires, the pair circuit recovered the earlier runtime loss in all six rounds at both four and eight workers. At four, direct writes reduced time by 24% relative to clearing and 19% relative to fresh allocation. At eight the reductions were 15% and 6%. The peak at eight was 261.3 MiB, 84.1 MiB below fresh allocation. The chain retained its peak reduction of about 252 MiB and its time fell another 18% at four workers and 7% at eight relative to clearing. The 22-wire independent chains improved by 26% at four workers relative to clearing. One-worker runs use unchanged arithmetic.

These timings measure complete evolution. Other gates can dominate. At 22 wires and four workers the real circuit remained 2.7% slower than fresh allocation. Mixed took 8.5% longer than growth with clearing in the main comparison, with direct-write times ranging from 132.4 to 178.6 ms. The repeated split fixture took 4.3% longer than the preceding build in all six rounds. The triple-input fixture, which retains the preceding expansion method, took 17.88 ms at eight workers vs 11.32 ms at four. Increasing worker count does not always help.

## Separating kernel and build effects

An additional [probe](direct-rows-probe.patch) selects the old or new method at runtime in the same executable. It can also trace eligible joins in a separate untimed process. The [driver](check_direct_rows.py) compares the two production builds as well as both probe settings, shuffling build and fixture order using seed 311. [Twelve rounds](direct-rows-controls.csv) used 22 wires and four workers. Median milliseconds are shown below.

| Circuit | Eligible joins | Before | After | Probe clearing | Probe direct |
|---|---:|---:|---:|---:|---:|
| Pairs | 2 | 10.56 | 7.63 | 10.71 | 7.58 |
| Real | 4 | 132.00 | 128.77 | 132.49 | 128.46 |
| Mixed | 4 | 136.13 | 131.63 | 134.63 | 132.97 |
| Split | 0 | 50.51 | 53.17 | 53.14 | 53.12 |
| Balanced | 0 | 6.53 | 6.91 | 6.94 | 6.84 |

The mixed slowdown did not repeat. The split slowdown did repeat between production builds, despite zero eligible joins. Toggling within the probe had negligible effect there, as expected. Balanced also had zero hits. The fresh allocation path shares the factored-out indexing expression in the new build. Changes to generated code are a possible explanation. These measurements do not establish the cause. A useful follow-up is to isolate the fresh-path refactor while retaining direct writes. For replay, apply the probe patch to a fourth tree based on the current source and build as below, then run the driver with the clearing, direct and probe worker paths in that order.

The bounded comparison reproduced the preceding combined hash across 28 fixtures (19,972,096 amplitudes and 7,168 shots per configuration), and the short allowance failed at the expected gate. Forcing growth to move or fail gave the same output digests, with RSS returning to the levels seen with fresh allocations. A complete allocation failure was outside the test. The three-worker H₂ regression reproduced all 371,712 complex amplitudes by digest and all 18 final energies, with trial counts 22/23/22 and 25/25/24 across workers.

## Checks and replay

The output comparisons cover 105,644,032 amplitude lookups and 27,648 shots for each build and worker count, at seeds 42, 159 and 1027. The recorded SHA-256 values include both components of each amplitude and the ordered shots. The independent chains use three slices through the combined state, as in the [original protocol](group-growth.md#allocator-dependence-and-correctness). The other fixtures use every address. The maximum group sizes and digests also match the earlier measurements. The [bounded comparison](direct-rows-bounded.csv) checks tight, unrestricted and one-byte-short allowances using the public solver. The [allocator check](direct-rows-allocator.csv) covers moving and refused growth on real, mixed and pair circuits. The [three-worker H₂ regression](direct-rows-h2.csv) checks trial digests and final energies against the [saved results](../chemistry-readout/trial-reference.csv). Its small factors do not exercise the new kernel.

The core passed 421 release tests. All seven tensor-join tests passed under AddressSanitizer on nightly, including a new check of both donor positions, buffer capacity, signed zeros and subnormals at three and four workers, around the size threshold and at equal and unequal input lengths. Miri was unavailable on the installed nightly. The WebAssembly library compiled. The change is native only, and the browser runtime was outside this check. Clippy completed with the existing 18 warnings.

Build in three separate copies of the current sources, including the benchmark files, with separate Cargo target directories. Apply the [direct-write baseline patch](direct-rows-baseline.patch) in the second tree to restore growth with clearing. For the original allocator, apply that patch then the [growth baseline patch](group-growth-baseline.patch) in the third tree. The patches reproduced the original files byte for byte here. For the clear-only pilot apply the [parallel clear patch](direct-rows-clear.patch) on top of growth with clearing. Use Python 3.11 or later.

```sh
b=docs/benchmarks/dense-crossover
# Run in each source tree with a different output directory.
python3 "$b/compare_group_growth.py" build /tmp/direct
# From the current checkout, after building /tmp/cleared and /tmp/original.
python3 "$b/compare_group_growth.py" /tmp/cleared/worker /tmp/direct/worker /tmp/original/worker
python3 "$b/check_growth_allocator.py" /tmp/cleared/trace/worker /tmp/direct/trace/worker /tmp/events.csv
man=crates/quantsim_core/Cargo.toml
cargo test --locked --release --manifest-path "$man" --lib --tests
RUSTFLAGS=-Zsanitizer=address CARGO_TARGET_DIR=/tmp/qs-asan cargo +nightly test --locked --manifest-path "$man" --lib --target aarch64-apple-darwin grouped::rejoin::tests
```
