# Finding occupied regions during an exact split check

The [tensor transfer comparison](tensor-transfer.md) measures subsequent improvements to joining factors and moving amplitudes after a successful split. For replay from the later source, first apply its baseline patch in a separate copy.

December 5, 2026. When the [two-column check](split-minors.md) is inconclusive, the grouped solver searches for a pivot and checks whole rows for proportionality. With two occupied addresses away from the probes, it can walk the same empty region for many wires. Two changes reduce that work. [Core and tests](../../../crates/quantsim_core/src/core/grouped/split.rs)

1. Remember an occupied address from the last column that failed. Try its column first for the next wire, using that wire's own pivot side and rounded complex multiplier. Only a fresh inequality rules out the new split. This takes one index and works even on dense factors.
2. At 512 amplitudes or more, partition the factor into 64 contiguous regions. Set a bit for each region containing a nonzero component. Stop and use the ordinary scan if more than 16 regions are occupied. Otherwise search for the pivot in the occupied regions and project their addresses onto the pivot row for each comparison. This takes one 64-bit word and the region length on the stack. The map is rebuilt after each successful split. It is a separate pass only when the initial minor check is inconclusive or a previous split left a smaller factor to check. The ordinary scan remains the worst case.

The map reduces the number of entries examined in subsequent checks. It leaves the state buffer and its storage size unchanged. A preliminary list of up to 32 individual addresses gave a sharp slowdown on an 18-wire control when support grew from 32 to 64 entries, from 19.58 to 45.04 ms. The region map handles either count in the same way if they occupy the same regions. Its own cutoff depends on occupied regions. The 64-region layout and quarter-occupancy limit are heuristics. A test covers the transition from 16 to 17 regions.

## Why the result stays identical

A bitwise OR of both components across eight amplitudes, with the sign bit discarded, detects all nonzeros including subnormals. An empty region contains only signed zeros. Searching occupied regions in order with the existing pivot function preserves the last maximum, including ties. If all scores underflow to zero, the last address wins as in the full search. An already supplied pivot from fused division remains valid.

For a finite complex multiplier, a pair of zeros always passes the row equality test. Projecting every occupied address onto the selected side covers every column that could fail, including a column occupied only on the opposite side. Rechecking a column twice gives the same result. A nonfinite multiplier uses the full row after testing the optional hint. These decisions use the original rounded product and equality. Once a wire qualifies, the solver constructs its remainder in the original order, including the signs of zero entries. The first qualifying wire, factor order and sampling procedure stay unchanged. There is no tolerance or truncation in this check.

## Sparse layout and worker sweep

The [runner](release_wire.rs) joins and detaches the same wire 12 times. It checks the expected largest factor on the last two prefixes and verifies the number of occupied addresses on export. The original family uses two endpoints or moves them by flipping every third target. The spread and reverse families add alternating Rx and Ry gates starting from opposite ends of the offset factor. Each additional rotated wire doubles support. The attachment wire stays unrotated. Both prefix lengths have the support count shown below.

Release builds on an Apple M1 Max. Each entry is median evolution milliseconds before / after, across the two prefix lengths and four alternating runs. The timer excludes construction, readout and shots. RSS is whole-process maximum from wait4 with export disabled, across the family of widths. The baseline includes the two-column check. [All 9–18 wire samples](support-release.csv) · [Driver](compare_release.py)

| Wires | Layout | Occupied addresses | 1 worker (ms) | 4 workers (ms) |
|---:|---|---:|---:|---:|
| 9 | endpoints | 2 | 0.081 / 0.061 | 0.080 / 0.060 |
| 9 | offset | 2 | 0.083 / 0.054 | 0.083 / 0.054 |
| 12 | endpoints | 2 | 0.469 / 0.275 | 0.472 / 0.276 |
| 12 | offset | 2 | 0.593 / 0.299 | 0.586 / 0.299 |
| 16 | endpoints | 2 | 8.014 / 3.956 | 8.122 / 3.915 |
| 16 | offset | 2 | 12.932 / 4.314 | 13.391 / 4.495 |
| 18 | endpoints | 2 | 34.579 / 16.691 | 25.641 / 8.775 |
| 18 | offset | 2 | 45.145 / 19.005 | 35.105 / 10.333 |
| 18 | spread | 4 | 45.663 / 19.533 | 35.463 / 10.735 |
| 18 | spread | 32 | 45.793 / 19.489 | 35.541 / 11.038 |
| 18 | spread | 64 | 46.045 / 20.292 | 35.682 / 11.247 |
| 18 | spread | 512 | 45.692 / 20.551 | 35.870 / 11.659 |
| 18 | spread | 131072 | 23.044 / 21.476 | 14.835 / 13.159 |
| 18 | reverse | 4 | 41.852 / 18.174 | 33.378 / 10.683 |
| 18 | reverse | 32 | 25.552 / 21.654 | 17.088 / 13.204 |
| 18 | reverse | 64 | 24.484 / 21.313 | 16.116 / 12.613 |
| 18 | reverse | 512 | 23.618 / 21.409 | 15.517 / 12.967 |
| 18 | reverse | 131072 | 22.564 / 21.101 | 14.480 / 12.613 |

| Family | 1 worker peak (MiB) | 4 worker peak (MiB) |
|---|---:|---:|
| original | 10.7 / 10.7 | 14.9 / 13.1 |
| spread | 12.9 / 12.9 | 15.2 / 13.2 |
| reverse | 11.0 / 11.0 | 15.2 / 13.2 |

The 76 prefixes yielded identical bytes for 7,964,672 complex amplitudes and 19,456 ordered shots per build and worker count. A temporary WebAssembly adapter using the same runner's circuit construction, support and group-size assertions, and output serialization verified these same prefixes in Node. All 362 native core tests passed.

A separate instrumented build counted nonempty regions on each 18-wire factor that reached the exact check. At 32 occupied addresses, the forward layout used two regions on all 24 checks of the final prefix. The reverse layout used 32 on all 24 checks, exceeding the limit. At 512 addresses, the forward layout still used two regions. The reverse used 32 or 64. This explains why the forward case benefits most. The reverse case can still reuse a failing column. Its baseline also finds mismatches earlier, so comparing speedup ratios alone overstates the difference in final runtimes. [Region counts](support-regions.csv)

## H₂ control

Both builds reuse the Ry/CX layout and run the [same nine geometries](../chemistry-readout/trial-sweep.md) in each basis. Native time sums the public amplitude calls across workers. Ready and full times measure elapsed seconds after and before worker initialization, respectively, through receipt of the last result. Two runs in opposite order, mean times and maximum sampled process-tree RSS (10 ms intervals, shared pages may be counted repeatedly). All 371,712 complex amplitudes matched the saved digests per configuration and all 18 final energies were identical. [Samples](support-h2.csv)

| Orbitals | Workers | Native calls (s) | Ready (s) | Full sweep (s) | Peak (MiB) |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 0.122 / 0.123 | 0.455 / 0.468 | 0.840 / 0.972 | 137 / 137 |
| 28 | 5 | 0.135 / 0.135 | 0.133 / 0.133 | 0.560 / 0.561 | 606 / 609 |
| 28 | 9 | 0.145 / 0.146 | 0.101 / 0.097 | 0.599 / 0.607 | 1054 / 1054 |
| 60 | 1 | 1.307 / 1.307 | 3.957 / 3.955 | 4.336 / 4.334 | 480 / 481 |
| 60 | 5 | 1.449 / 1.452 | 1.120 / 1.107 | 1.547 / 1.537 | 2303 / 2312 |
| 60 | 9 | 1.566 / 1.597 | 0.838 / 0.856 | 1.350 / 1.402 | 4125 / 4135 |

## General circuit controls

Native grouped evolution in milliseconds, excluding construction, sampling and export. Medians across three seeds and four paired rounds with alternating build order. The 57 circuits yielded identical output digests for every build and worker count, covering 10,073,136 amplitudes and 14,592 seeded shots per configuration. [All native samples](support-native.csv)

| Family | Wires | 1 worker | 2 workers | 4 workers |
|---|---:|---:|---:|---:|
| boundary | 12 | 0.617 / 0.624 | 0.629 / 0.630 | 0.629 / 0.634 |
| boundary | 15 | 4.282 / 4.322 | 4.304 / 4.316 | 4.304 / 4.318 |
| boundary | 16 | 7.856 / 7.935 | 7.148 / 7.212 | 11.178 / 11.346 |
| boundary | 17 | 15.340 / 15.352 | 14.207 / 14.272 | 18.025 / 18.024 |
| boundary | 18 | 31.143 / 31.209 | 24.638 / 24.785 | 20.299 / 20.375 |
| boundary | 20 | 122.022 / 122.450 | 96.248 / 97.234 | 62.246 / 62.192 |
| matrix | 10 | 0.393 / 0.392 | 0.390 / 0.391 | 0.391 / 0.392 |
| matrix | 12 | 1.217 / 1.218 | 1.212 / 1.211 | 1.215 / 1.213 |
| matrix | 15 | 8.470 / 8.516 | 8.493 / 8.488 | 8.474 / 8.496 |
| matrix | 16 | 15.246 / 15.313 | 11.185 / 11.191 | 12.260 / 12.436 |
| coupled | 4 | 0.034 / 0.034 | 0.034 / 0.034 | 0.034 / 0.034 |
| coupled | 10 | 0.328 / 0.332 | 0.330 / 0.332 | 0.333 / 0.328 |
| coupled | 16 | 12.258 / 12.244 | 9.428 / 9.485 | 12.300 / 12.369 |
| coupled | 18 | 47.549 / 47.542 | 34.100 / 34.309 | 22.676 / 23.013 |
| exchange | 10 | 0.310 / 0.313 | 0.310 / 0.313 | 0.313 / 0.317 |
| exchange | 12 | 0.965 / 0.985 | 0.976 / 0.984 | 0.981 / 0.985 |
| exchange | 16 | 12.523 / 12.655 | 9.607 / 9.638 | 12.076 / 11.970 |
| exchange | 18 | 48.044 / 48.210 | 34.426 / 34.350 | 22.186 / 21.644 |
| exchange | 20 | 188.183 / 187.000 | 129.916 / 130.005 | 70.351 / 69.822 |

WebAssembly in Node 22.16.0 includes construction, full export and 256 shots. All 189 prefixes matched byte for byte. The table gives median milliseconds at 16 wires. [Portable samples](support-browser.csv)

| Family | Before / after (ms) |
|---|---:|
| boundary | 19.479 / 19.509 |
| matrix | 28.561 / 28.551 |
| coupled | 24.905 / 24.828 |
| exchange | 25.985 / 25.935 |

The general controls show small gains and regressions. The 60-orbital native calls stayed at 1.307 s with one worker, and the nine-worker full mean rose by 52 ms. The 28-orbital one-worker full mean rose by 132 ms, including a 13 ms increase after initialization. These cases rarely benefit from skipping empty regions. The sparse comparison is the evidence for keeping the change.

## Replay

In a separate copy of the measured tree, apply the [baseline patch](support-baseline.patch) to restore the previous split implementation. Build the release runner in that copy with the commands below, then build the candidate in the current checkout with the output folder changed to /tmp/region-after. The comparison driver requires Python 3.11 or later and the wait4 interface. For the general and molecular comparisons use the [previous protocol](split-minors.md#replay) with the same two builds. To reproduce the region counts, count nonempty chunks of 4,096 entries at the start of each split_singleton call on a factor of 2¹⁸ amplitudes in a separate instrumented build.

```sh
mkdir -p /tmp/region-before
PYTHONPATH=docs/benchmarks/mixed-boundary python3 -c 'from run import build, Path; build(Path("/tmp/region-before"), Path("docs/benchmarks/dense-crossover/release_wire.rs"))'
python3 docs/benchmarks/dense-crossover/compare_release.py /tmp/region-before/worker /tmp/region-after/worker
```
