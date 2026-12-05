# Moving amplitudes when factors join and separate

The [rejoin comparison](rejoin-capacity.md) covers reusing capacity after a budget-limited split. For replay from the later source, first apply its baseline patch in a separate copy.

December 5, 2026. The [occupied region check](occupied-regions.md) speeds up deciding whether a wire separates. Successful splits still move the retained amplitudes, and joining those factors again constructs a tensor product. This experiment measures both transfers. [Join implementation](../../../crates/quantsim_core/src/core/grouped.rs) · [Split implementation and tests](../../../crates/quantsim_core/src/core/grouped/split.rs)

| Operation | Condition | Transfer |
|---|---|---|
| Sequential join | Two factors | Append the ordered products to the reserved buffer in one pass |
| Sequential join | Low factor has two amplitudes | Precompute the two initial complex products, then emit a pair for each high amplitude |
| Parallel join | Existing native worker and size thresholds | Keep the original indexed parallel product |
| Join | More than two factors | Keep the original ordered passes |
| Detach to a new buffer | Lowest bit | Take the selected entry from each pair and scale it |
| Detach to a new buffer | Runs of 8 or more amplitudes | Copy contiguous slices at unit scale, otherwise append scaled slices |
| Detach in place | Runs of 8 or more at unit scale | Move each slice directly to its destination, skipping a run already in place |
| Other detachments | Short runs, scaled in-place transfer or final singleton | Keep the indexed transfer |

The tensor entry remains (1 × low) × high in complex arithmetic, including the first multiplication to preserve signed zeros. For a wire at bit b each run has 2ᵇ entries. The selected side is the first or second run of each pair. The previous indexing formula inserts that bit into every individual address. Copying the runs in order gives the same sequence. At scale exactly one, copying preserves every finite bit including subnormals and signed zeros. At any other scale the same rounded multiplication remains. For in-place compaction the destination of a run ends before the next source begins. Allocation sizes, admission checks, factor order and the split decision are unchanged. No extra scratch buffer is needed. Eight entries is a heuristic for copying a run.

## Detachment position and memory limit

The [position fixture](release_position.rs) prepares two equal-width trees, joins them and releases a leaf. The chosen leaf occupies local bit 0, 2, n/2 or n−1 after the join. The detached state is |0⟩, |1⟩ or |+⟩. The plus state uses CZ twice to entangle and release it, requiring the retained row to be multiplied by √2. The other states use CX and retain the low or high branch at unit scale. The budget equals the bytes needed for the joined factor plus both live inputs, 16 × (2ⁿ + 2 × 2^(n/2)). At 18 wires this is 4,210,688 bytes. Reducing the budget by one byte fails the join. With this budget the split compacts in place and retains capacity. With no limit it allocates a half-sized remainder. The driver compares every amplitude and shot between those two policies, both builds and both worker counts.

Complete grouped evolution in milliseconds, excluding construction, export and sampling. Before / after medians across four alternating runs and the three detached states. One and four native workers on an Apple M1 Max. The baseline includes the occupied region check. [All 72 cases](tensor-positions.csv)

| Wires | Local bit | 1 worker, new buffer | 1 worker, in place | 4 workers, new buffer | 4 workers, in place |
|---:|---:|---:|---:|---:|---:|
| 12 | 0 | 0.028 / 0.022 | 0.030 / 0.023 | 0.028 / 0.023 | 0.029 / 0.023 |
| 12 | 2 | 0.027 / 0.022 | 0.028 / 0.022 | 0.027 / 0.022 | 0.028 / 0.022 |
| 12 | 6 | 0.026 / 0.019 | 0.026 / 0.019 | 0.026 / 0.020 | 0.026 / 0.019 |
| 12 | 11 | 0.026 / 0.020 | 0.027 / 0.019 | 0.026 / 0.020 | 0.026 / 0.019 |
| 16 | 0 | 0.377 / 0.305 | 0.365 / 0.313 | 0.407 / 0.331 | 0.375 / 0.289 |
| 16 | 2 | 0.350 / 0.289 | 0.344 / 0.288 | 0.379 / 0.302 | 0.444 / 0.345 |
| 16 | 8 | 0.328 / 0.257 | 0.327 / 0.262 | 0.348 / 0.276 | 0.394 / 0.318 |
| 16 | 15 | 0.327 / 0.260 | 0.327 / 0.243 | 0.353 / 0.264 | 0.372 / 0.266 |
| 18 | 0 | 1.496 / 1.149 | 1.495 / 1.187 | 0.817 / 0.752 | 0.827 / 0.834 |
| 18 | 2 | 1.422 / 1.100 | 1.424 / 1.097 | 0.771 / 0.777 | 0.799 / 0.801 |
| 18 | 9 | 1.348 / 0.965 | 1.346 / 0.956 | 0.759 / 0.708 | 0.799 / 0.778 |
| 18 | 17 | 1.348 / 0.965 | 1.357 / 0.916 | 0.791 / 0.753 | 0.876 / 0.774 |

## Time spent transferring a row

A separate instrumented build timed populate_join for the 18-wire factor and the successful transfer from just before constructing the remainder through its replacement or truncation. The join timer excludes reserving the destination. The detach timer includes allocation when needed and excludes proportionality checks and wire bookkeeping. A trace verified local bit, pivot side, scale and in-place flag. Median microseconds over six alternating runs on one worker. Join covers all three states and both memory policies. Unit-scale detach covers both branch orientations. [Stage samples](tensor-stages.csv)

| Local bit | Join | Detach, new, unit | Detach, in place, unit | Detach, new, √2 | Detach, in place, √2 |
|---:|---:|---:|---:|---:|---:|
| 0 | 472.6 / 151.1 | 133.0 / 96.9 | 107.0 / 106.1 | 103.5 / 66.2 | 109.4 / 106.2 |
| 2 | 474.8 / 148.5 | 105.9 / 112.5 | 109.5 / 108.5 | 106.9 / 109.6 | 108.3 / 105.1 |
| 9 | 475.3 / 148.2 | 105.0 / 47.8 | 109.5 / 38.0 | 104.9 / 46.9 | 109.7 / 105.9 |
| 17 | 477.8 / 148.2 | 104.9 / 44.2 | 120.5 / 14.0 | 106.4 / 44.0 | 109.5 / 105.4 |

The join accounts for most of the single-worker gain, saving roughly 325 µs per 18-wire factor in this profile. Long runs help the transfer itself, especially in place at unit scale. The four-entry runs retain their indexed transfer. The scaled in-place transfer also keeps its original loop. The measurements include both low and high branches. The low branch at the highest bit needs only truncation at unit scale.

## Whole-process memory at 22 wires

This case releases the highest local bit in state |0⟩. The join needs a 64 MiB output and 64 KiB of live inputs. The fresh policy then holds a 32 MiB remainder beside the joined factor during detachment and releases the original allocation. The tight policy retains the 64 MiB allocation and truncates its length, with the low half already in position. Peak memory and final allocated capacity measure different costs. The tight budget is a limit on dense factor buffers. The process also holds the program, stacks and other allocations. Median full evolution time and largest high-water RSS across five alternating fresh processes, excluding output export. [Samples](tensor-memory.csv)

| Workers | Policy | Evolution (ms) | Peak RSS (MiB) |
|---:|---|---:|---:|
| 1 | fresh | 29.574 / 23.049 | 98.6 / 98.6 |
| 1 | tight | 27.352 / 19.581 | 66.6 / 66.6 |
| 4 | fresh | 14.079 / 14.764 | 99.0 / 99.0 |
| 4 | tight | 16.447 / 10.943 | 67.0 / 67.0 |

Within each policy the two builds have similar peak RSS. The 32 MiB difference between policies was already present before this change. In the four-worker fresh policy the candidate median increased by 0.685 ms. Individual times ranged from 14.047 to 15.023 ms before and 13.758 to 15.194 ms after. The parallel join is unchanged. Every one of the 4,194,304 amplitudes and 256 seeded shots matched by digest across both builds, worker counts and policies.

## Repeated attachment and release

The [previous sparse fixture](occupied-regions.md#sparse-layout-and-worker-sweep) repeats attachment and release 12 times. Each timing is the median of the final two prefix lengths over four alternating runs. RSS gives the maximum whole-process high-water mark for the family measured with wait4, with export disabled. [Samples](tensor-release.csv)

| Wires | Layout | Occupied addresses | 1 worker (ms) | 4 workers (ms) |
|---:|---|---:|---:|---:|
| 9 | endpoints | 2 | 0.060 / 0.054 | 0.060 / 0.053 |
| 9 | offset | 2 | 0.053 / 0.045 | 0.053 / 0.046 |
| 12 | endpoints | 2 | 0.279 / 0.209 | 0.276 / 0.214 |
| 12 | offset | 2 | 0.301 / 0.232 | 0.299 / 0.236 |
| 16 | endpoints | 2 | 3.963 / 3.012 | 3.947 / 2.950 |
| 16 | offset | 2 | 4.333 / 3.461 | 7.182 / 3.610 |
| 18 | endpoints | 2 | 16.847 / 11.968 | 8.827 / 8.027 |
| 18 | offset | 2 | 19.294 / 14.269 | 10.308 / 9.531 |
| 18 | spread | 4 | 19.510 / 14.969 | 10.735 / 9.920 |
| 18 | spread | 32 | 19.573 / 15.043 | 10.929 / 10.121 |
| 18 | spread | 64 | 19.995 / 15.474 | 11.273 / 10.424 |
| 18 | spread | 512 | 20.461 / 15.926 | 11.693 / 10.866 |
| 18 | spread | 131072 | 21.578 / 17.032 | 13.234 / 12.403 |
| 18 | reverse | 4 | 18.188 / 13.541 | 10.552 / 9.715 |
| 18 | reverse | 32 | 21.496 / 16.803 | 13.128 / 12.229 |
| 18 | reverse | 64 | 21.257 / 16.644 | 12.532 / 11.831 |
| 18 | reverse | 512 | 21.523 / 16.691 | 12.806 / 12.078 |
| 18 | reverse | 131072 | 20.977 / 16.376 | 12.666 / 11.877 |

| Family | 1 worker peak (MiB) | 4 worker peak (MiB) |
|---|---:|---:|
| original | 10.7 / 10.7 | 13.0 / 13.0 |
| spread | 12.4 / 10.9 | 13.2 / 13.2 |
| reverse | 11.0 / 11.0 | 13.2 / 13.2 |
| positions | 9.0 / 9.0 | 11.3 / 11.2 |

## H₂ control

Both builds reuse the Ry/CX layout and run the [same nine geometries](../chemistry-readout/trial-sweep.md) in each basis. Native time sums the public amplitude calls across workers. Ready and full times measure elapsed seconds after and before worker initialization, respectively, through receipt of the last result. Two runs in opposite order, mean times and maximum sampled process-tree RSS (10 ms intervals, shared pages may be counted repeatedly). All 371,712 complex amplitudes matched the saved digests per configuration and all 18 final energies were identical. [Samples](tensor-h2.csv)

| Orbitals | Workers | Native calls (s) | Ready (s) | Full sweep (s) | Peak (MiB) |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 0.121 / 0.123 | 0.455 / 0.466 | 0.841 / 0.968 | 137 / 137 |
| 28 | 5 | 0.136 / 0.134 | 0.135 / 0.136 | 0.566 / 0.565 | 605 / 610 |
| 28 | 9 | 0.148 / 0.147 | 0.113 / 0.100 | 0.613 / 0.602 | 1055 / 1059 |
| 60 | 1 | 1.309 / 1.308 | 3.958 / 3.971 | 4.334 / 4.348 | 480 / 482 |
| 60 | 5 | 1.445 / 1.445 | 1.130 / 1.126 | 1.560 / 1.554 | 2310 / 2307 |
| 60 | 9 | 1.589 / 1.564 | 0.776 / 0.804 | 1.289 / 1.312 | 4130 / 4127 |

## General circuit controls

Native grouped evolution in milliseconds, excluding construction, sampling and export. Medians across three seeds and four paired rounds with alternating build order. The 57 circuits yielded identical output digests for every build and worker count, covering 10,073,136 amplitudes and 14,592 seeded shots per configuration. [All native samples](tensor-native.csv)

| Family | Wires | 1 worker | 2 workers | 4 workers |
|---|---:|---:|---:|---:|
| boundary | 12 | 0.625 / 0.622 | 0.628 / 0.619 | 0.630 / 0.618 |
| boundary | 15 | 4.282 / 4.241 | 4.315 / 4.258 | 4.322 / 4.249 |
| boundary | 16 | 7.920 / 7.739 | 7.434 / 6.960 | 11.158 / 10.698 |
| boundary | 17 | 15.349 / 15.023 | 14.271 / 13.917 | 17.888 / 17.338 |
| boundary | 18 | 31.206 / 30.490 | 24.776 / 23.978 | 20.426 / 19.637 |
| boundary | 20 | 122.544 / 121.127 | 97.078 / 93.665 | 63.326 / 62.011 |
| matrix | 10 | 0.394 / 0.387 | 0.394 / 0.387 | 0.390 / 0.387 |
| matrix | 12 | 1.220 / 1.206 | 1.222 / 1.210 | 1.216 / 1.203 |
| matrix | 15 | 8.466 / 8.449 | 8.511 / 8.409 | 8.472 / 8.414 |
| matrix | 16 | 15.253 / 15.167 | 11.423 / 11.015 | 12.432 / 12.208 |
| coupled | 4 | 0.034 / 0.034 | 0.034 / 0.034 | 0.034 / 0.034 |
| coupled | 10 | 0.326 / 0.331 | 0.330 / 0.330 | 0.333 / 0.326 |
| coupled | 16 | 12.162 / 12.116 | 9.572 / 9.351 | 12.272 / 12.274 |
| coupled | 18 | 47.537 / 46.821 | 34.281 / 33.406 | 22.683 / 22.351 |
| exchange | 10 | 0.308 / 0.310 | 0.310 / 0.310 | 0.315 / 0.310 |
| exchange | 12 | 0.966 / 0.972 | 0.973 / 0.971 | 0.989 / 0.973 |
| exchange | 16 | 12.583 / 12.544 | 9.687 / 9.396 | 11.888 / 11.633 |
| exchange | 18 | 47.874 / 47.345 | 34.399 / 33.692 | 22.331 / 22.172 |
| exchange | 20 | 186.804 / 183.895 | 129.943 / 127.066 | 69.538 / 69.714 |

WebAssembly in Node 22.16.0 includes construction, full export and 256 shots. All 189 prefixes matched byte for byte. The table gives median milliseconds at 16 wires. [Portable samples](tensor-browser.csv)

| Family | Before / after (ms) |
|---|---:|
| boundary | 19.556 / 19.321 |
| matrix | 28.592 / 28.346 |
| coupled | 24.868 / 24.725 |
| exchange | 25.946 / 25.782 |

## Verification and replay

The position driver compared the bounded and unbounded results byte for byte within each build. Across 72 cases it verified 7,962,624 amplitudes and 18,432 seeded shots per build and worker count. All 76 repeated-release prefixes also matched, including 7,964,672 amplitudes and 19,456 shots. Temporary WebAssembly adapters ran the same 72 position and 76 repeated-release cases through the public APIs in Node and compared full outputs across portable builds. The 22-wire check ran on native only. The native release core passed 364 tests, including checks of signed zeros, subnormals, the next representable scale above one, and the reserved capacity and pointers across all transfer positions. Clippy reported 18 existing warnings.

The mixed and molecular controls have smaller differences. On the 60-orbital molecular sweep, single-worker native time changed from 1.309 to 1.308 s and full time rose by 14 ms. The 28-orbital single-worker full mean rose by 127 ms, including an 11 ms increase after initialization. The position and repeated-release cases provide the evidence for the transfer change.

In a separate copy of the measured checkout apply the [baseline patch](tensor-baseline.patch). Use the [earlier build and replay commands](occupied-regions.md#replay) for repeated releases, mixed controls and H₂. For the position sweep use the commands below, building the same runner in the baseline and candidate checkouts with different output folders. The comparison driver requires Python 3.11 or later and wait4. For stage timings insert timers immediately around populate_join and around the block from just before the in-place branch until the remainder has been stored in split_singleton. Log only the 18-wire factors, outside both timed blocks.

```sh
mkdir -p /tmp/position-before
PYTHONPATH=docs/benchmarks/mixed-boundary python3 -c 'from run import build, Path; build(Path("/tmp/position-before"), Path("docs/benchmarks/dense-crossover/release_position.rs"))'
# Repeat in the candidate checkout with /tmp/position-after.
driver=docs/benchmarks/dense-crossover/compare_release.py
python3 "$driver" --positions /tmp/position-before/worker /tmp/position-after/worker
python3 "$driver" --memory /tmp/position-before/worker /tmp/position-after/worker
```
