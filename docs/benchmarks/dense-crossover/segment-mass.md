# Composing rounded sums across consecutive segments

The [subsequent fallback comparison](resume-mass.md) measures the final ordered fold when a tile prediction cannot be applied.

December 5, 2026. The [scheduling comparison](schedule.md) found two apparent regressions on one and two workers at 16 wires. We first repeated the original comparison with more warm observations. We then tested extensions to the squared-magnitude calculation and the ordered norm. The useful change was in the parallel tile predictor on AArch64 with NEON.

## Rechecking the earlier comparison

Median grouped evolution in milliseconds, before and after the scheduling change. Three seeds, six measured calls per seed after one warmup and six paired rounds with alternating build and worker order. Each cell contains 108 observations. The timer excludes construction and export. [Samples](segment-recheck.csv) · [Runner](repeat_factors.rs) · [Driver](recheck_factors.py)

| 16-wire case | Workers | Before scheduling | After scheduling |
|---|---:|---:|---:|
| Mixed | 1 | 7.177 | 7.229 |
| Mixed | 2 | 6.693 | 6.738 |
| Exchange | 1 | 11.546 | 11.555 |
| Exchange | 2 | 8.635 | 8.613 |

The earlier 5.6% and 7.1% regressions did not reproduce at that magnitude under this warm protocol. The one-worker mixed difference is 0.7%. These observations share a process within each round, and the earlier protocol measured individual calls on each circuit. Timing variation and the measurement protocol both matter.

## What changed

The trials on the standalone read-only sum included blocks of 16–256 values, four to sixteen interleaved lanes, checking all lane mismatches at once and replacing interleaved lanes with consecutive segments. An experiment also combined gate updates with sums on slabs of 256–16,384 amplitudes. None gave a consistent speed benefit at one and two workers. The standalone sum retains its previous algorithm. The [pair calculation](../../../crates/quantsim_core/src/core/grouped/mass.rs) now exposes its register arithmetic separately from the restoration of positive zeros. The parallel predictor reuses this arithmetic without writing amplitudes.

The [tile predictor](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs) needs the rounded sum for two starting values. It guesses the starting binary exponent from the preceding gate's prefix. The existing four interleaved lanes can establish a common increment if every term is independent of the low bit of the running sum. A half-spacing tie can break that condition. The new predictor divides a 1,024-entry tile into eight consecutive segments of 128 and measures each segment for both low bits. The eight calculations are independent and their results are composed in address order. The segments are internal to one worker, with no extra tasks or heap allocations. This method can include ties in the fast path. A portable implementation was slower in the exploratory ARM comparison, so explicit segmented arithmetic is limited to the NEON build. Other native targets keep the interleaved method. The new method runs only during prediction for a fused parallel pair update. The repair pass, final application, worker policy and WebAssembly stay unchanged.

## Why the ordered result is preserved

In the interval [2ᵉ, 2ᵉ⁺¹) of normal positive binary64 values, every representable value has the same spacing. Adding an even integer number of spacings to the starting value commutes with rounding to nearest, including ties to even, as long as the result remains inside the interval. A segment therefore needs only the results for starts at the bottom B and its next representable value B+1, where indices count spacings. For input index x of parity p, the result index is x + (end[p] − (B+p)). Apply this formula to each segment in sequence, updating p at each boundary. Repeat for the two starting indices to obtain the whole tile's transfer.

Squared magnitudes are nonnegative. Running sums are monotone, and rounding is monotone in the initial value. The odd trajectory bounds the even one from above. Checking its final exponent for each segment and for the composition rules out intermediate crossings on either trajectory. An invalid base, crossing or a rounded zero increment on the even trajectory declines the shortcut. A zero increment can conceal terms significant at a smaller incoming exponent. The prior scalar measurement handles those cases. The actual incoming sum is validated again when the transfer is applied, with a full ordered fold when needed. The argument assumes binary64 round-to-nearest-even and gradual underflow.

## How often does the prediction succeed?

A separate instrumented run applied both methods to identical tile inputs during the new solver's evolution. Three seeds per family and width, four workers. The counts include calls to the transfer predictor after the base-zero and all-zero shortcuts. The last column counts newly accepted predictions whose two endpoints differ from adjacent values. Both predictors' successful endpoints were checked against two full ordered scalar folds on every invocation. [Counts](segment-events.csv) · [Diagnostic patch](segment-probe.patch)

| Family | Wires | Predictor calls | Interleaved success | Segmented success | Newly accepted with parity dependence |
|---|---:|---:|---:|---:|---:|
| boundary | 16 | 21,294 | 92.8% | 99.0% | 1,318 |
| exchange | 16 | 28,350 | 95.1% | 99.1% | 1,134 |
| boundary | 18 | 87,336 | 97.3% | 99.7% | 2,101 |
| exchange | 18 | 115,896 | 98.2% | 99.8% | 1,761 |

The segmented version accepted every tile recognized by the interleaved check in this sample. All additional successes had nonadjacent endpoints. These counts measure the avoided scalar replay in Tile::predict. Whether a tile subsequently needs an exponent repair or a final ordered fold also depends on the incoming sum. The endpoint checks run outside the timing builds.

## Mixed circuits

Median grouped evolution in milliseconds, before / after, using the same scheduling policy. Three seeds and four alternating rounds, excluding construction, export and sampling. Apple M1 Max, macOS arm64, optimized Rust builds. The 1- and 2-worker configurations keep the original sum and never enter the new predictor. The 4- and 8-worker configurations can use it from 16 wires. [Samples](segment-native.csv)

| Family | Wires | 1 worker | 2 workers | 4 workers | 8 workers |
|---|---:|---:|---:|---:|---:|
| boundary | 12 | 0.533 / 0.540 | 0.535 / 0.549 | 0.536 / 0.537 | 0.536 / 0.535 |
| boundary | 15 | 3.916 / 3.969 | 3.945 / 3.973 | 3.976 / 3.969 | 3.986 / 3.980 |
| boundary | 16 | 7.210 / 7.300 | 6.780 / 7.006 | 5.168 / 4.764 | 8.831 / 8.763 |
| boundary | 17 | 13.890 / 14.002 | 13.078 / 12.985 | 9.179 / 8.631 | 12.560 / 12.556 |
| boundary | 18 | 28.570 / 28.582 | 22.507 / 22.400 | 15.787 / 14.827 | 17.232 / 17.183 |
| boundary | 20 | 115.091 / 115.223 | 89.380 / 88.788 | 56.079 / 53.147 | 45.354 / 45.004 |
| matrix | 10 | 0.346 / 0.351 | 0.350 / 0.350 | 0.347 / 0.352 | 0.349 / 0.351 |
| matrix | 12 | 1.098 / 1.105 | 1.105 / 1.102 | 1.098 / 1.100 | 1.100 / 1.097 |
| matrix | 15 | 8.029 / 8.066 | 8.045 / 8.035 | 8.041 / 8.031 | 8.034 / 8.042 |
| matrix | 16 | 14.423 / 14.442 | 10.366 / 10.371 | 7.490 / 7.155 | 10.923 / 11.031 |
| coupled | 4 | 0.038 / 0.038 | 0.038 / 0.038 | 0.038 / 0.038 | 0.038 / 0.038 |
| coupled | 10 | 0.290 / 0.291 | 0.290 / 0.295 | 0.295 / 0.293 | 0.292 / 0.291 |
| coupled | 16 | 11.355 / 11.391 | 8.598 / 8.581 | 6.502 / 5.829 | 10.234 / 10.217 |
| coupled | 18 | 44.188 / 44.288 | 31.345 / 31.030 | 19.360 / 17.798 | 18.080 / 17.427 |
| exchange | 10 | 0.283 / 0.285 | 0.286 / 0.284 | 0.284 / 0.285 | 0.287 / 0.284 |
| exchange | 12 | 0.878 / 0.886 | 0.891 / 0.893 | 0.895 / 0.894 | 0.896 / 0.895 |
| exchange | 16 | 11.703 / 11.713 | 8.754 / 8.694 | 5.443 / 4.865 | 7.982 / 7.786 |
| exchange | 18 | 44.733 / 44.573 | 31.526 / 31.144 | 17.382 / 16.093 | 17.793 / 16.957 |
| exchange | 20 | 177.439 / 177.394 | 119.788 / 119.378 | 63.866 / 60.311 | 47.367 / 44.603 |

At 16 wires the four-worker median fell by 7.8% for the mixed boundary, 4.5% for matrix powers, 10.4% for coupled gates and 10.6% for exchange. At 20 wires it fell by 5.2% for the mixed boundary and 5.6% for exchange. The eight-worker mixed timings showed little change. Performance varies with the amount of work per worker. Small differences on unaffected paths include a 3.3% increase in the two-worker 16-wire boundary in this short protocol.

The [longer warm comparison](segment-warm.csv) between the scheduled baseline and the final segmented build used the same 108-observation protocol as the earlier recheck. The 16-wire boundary medians were 7.300 / 7.294 ms with one worker and 6.906 / 6.846 ms with two. Exchange medians were 11.752 / 11.757 and 8.568 / 8.496 ms respectively. All four differences are under 1%.

## Memory and short circuits

Four workers, four paired rounds. Median first call and warm time, before / after in ms. Peak is the maximum process RSS in MiB over timing runs without export. Numeric cases count extra CX operations after a GHZ fanout, alternately detaching and rejoining the last leaf. The mixed case uses seed 311. The wide case has 256 independent Bell pairs. [Protocol](schedule.md#first-use-warm-use-and-peak-rss) · [All worker counts](segment-short.csv)

| Wires | Case | Workers | First (ms) | Warm (ms) | Peak RSS (MiB) |
|---:|---|---:|---:|---:|---:|
| 512 | pairs | 4 | 0.104 / 0.105 | 0.085 / 0.085 | 2.47 / 2.42 |
| 16 | 0 | 4 | 0.374 / 0.379 | 0.170 / 0.171 | 4.69 / 6.59 |
| 16 | 1 | 4 | 0.484 / 0.475 | 0.240 / 0.240 | 6.59 / 4.66 |
| 16 | 16 | 4 | 1.672 / 1.759 | 1.454 / 1.448 | 6.78 / 6.77 |
| 16 | mixed | 4 | 5.232 / 4.664 | 4.704 / 4.308 | 6.86 / 6.83 |
| 20 | mixed | 4 | 56.959 / 55.236 | 55.849 / 52.163 | 36.95 / 36.94 |

## Verification and replay

All 378 native core tests passed with four global workers. The new unit tests move adjacent half-spacing ties across every address of a full tile, including segment boundaries, and compare both endpoints and translated results with the scalar sum. Other tests cover a crossing within a segment, a crossing during composition, tiny positive mass, a short tile, invalid bases and nonfinite terms. The native sweep verified full exports of 10,073,136 complex amplitudes and 14,592 ordered shots across 57 circuits for each of one, two, four and eight workers. The short controls also matched at two, four and eight workers. The [portable sweep](segment-web.csv) matched all 189 prefixes against the earlier WebAssembly build. The [H₂ regression](segment-h2.csv) reproduced all 371,712 complex trial amplitudes by digest and all 18 energies exactly at one, five and nine geometry workers. Both H₂ bases use fewer circuit wires than the tile threshold. Clippy reported 18 existing warnings. Other host processors were not benchmarked.

For the comparison, apply the [baseline patch](segment-baseline.patch) in a separate copy and use the [scheduling replay](schedule.md#verification-and-replay) for the native, portable and short tests. For the warm comparison of the earlier scheduling change, also apply schedule-baseline.patch in a third copy. Build repeat_factors.rs using the same command as small_factors.rs in each copy and run the command below with binaries from the two earlier builds. For diagnostic counts, apply segment-probe.patch to a separate copy of the final source on ARM with NEON and build repeat_factors.rs there. The runner makes one warmup call even with zero timed repetitions. The three bits printed for each tile indicate old success, new success and nonadjacent scalar endpoints. Count occurrences by width and family.

```sh
b=docs/benchmarks/dense-crossover
python3 "$b/recheck_factors.py" /tmp/before-scheduling/worker /tmp/after-scheduling/worker
for n in 16 18; do
  for family in boundary exchange; do
    RAYON_NUM_THREADS=4 /tmp/probe/worker "$n" 0 "$family" 2>"/tmp/probe-$n-$family"
  done
done
```
