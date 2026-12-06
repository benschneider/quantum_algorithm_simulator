# Index repeated outputs by their independent coordinates

2026-12-05 · Follow-up to [compatible request counting](COMPATIBILITY.md). The prior implementation sorted compatible addresses before it could tell how many distinct evaluations were needed. This experiment compares ways to recognize a new address immediately and stop on the first one beyond the allowance.

## The key

The parity checks have the form Ax = b over GF(2). Choose pivot columns by elimination. If two compatible addresses agree on all nonpivot bits, their difference solves the homogeneous equations with all free coordinates zero. Back substitution gives zero on every pivot. Hence the addresses coincide. Keeping just the nonpivot bits gives a unique key for each compatible address. Fixed nonzero constants change the compatible set and leave the key construction valid.

When the physical register fits in 16 bits, use the original address directly. Otherwise eliminate high pivots first and move remaining high bits into vacant low positions. Use a direct table when the resulting coordinate count fits in 16 bits. Larger images keep sorting. The repeat probe and path-work allowance are unchanged. A first occurrence must pass all parity checks. On an occupied key, compare the complete address with the representative. A mismatch proves that the incoming address is incompatible, since two compatible addresses cannot share a key. An incompatible address arriving first leaves the slot empty. After evaluating the unique keys, scatter values in request order. The numerical path sum is unchanged.

Each table slot and each per-request ID takes two bytes. The direct table and the ID list each have a maximum payload of 128 KiB. The probe only selects batches of up to 65,536 with repeats, so one ID can be reserved for incompatible addresses. Unique physical keys and computed values require additional memory. The table is dropped before evaluation. Peak process RSS was slightly higher on some successful batches.

## Alternatives and evidence

The [ordinary dictionary](dictionary_screen.csv) took 1.284 ms against 0.886 ms for sorting on repeated 16-wire late requests. The [coordinate prototype](index_screen.csv) reduced the corresponding time from 0.883 to 0.598 ms. A [bucket prototype](buckets_screen.csv) used a direct slot for the first key and a dictionary for collisions. On [new seeds](group_confirm.csv) it regressed on a 20-wire fully occupied input with 14,445 distinct probability-weighted requests, from about 5.90 to 7.87 ms on seed 1083. The [coordinate prototype on those same seeds](index_group_confirm.csv) retained sorting for that image. We kept the coordinate method and reduced its IDs from 32 to 16 bits. Additional bucket checks are in [the boundary panel](group_boundary.csv) and [the reused panel](group_recheck.csv). The coordinate prototype also has a [boundary panel](index_boundary.csv).

The [final comparison](index_final.csv) uses untouched seeds 1121–1123. Each row below is a median across three seeds and three repetitions. Times include automatic planning and retrieval. Both columns use the same path budget. Peak RSS is in MiB. The 16- and 20-wire batches contain 65,536 requests.

| Wires | Circuit | Requests | Sorting ms | Current ms | Peak RSS, sorting / current |
|---:|---|---|---:|---:|---:|
| 16 | Eight late gates | Probability-weighted | 1.075 | 0.664 | 7.89 / 8.14 |
| 16 | Eight late gates | Repeated | 0.930 | 0.578 | 7.83 / 8.05 |
| 20 | Eight late gates | Probability-weighted | 1.241 | 0.712 | 7.98 / 8.19 |
| 20 | Eight late gates | Uniform | 1.193 | 1.185 | 7.86 / 7.91 |
| 20 | Four scattered gates, full input | Probability-weighted | 14.207 | 14.267 | 7.94 / 8.02 |

The median of the per-seed speed ratios was 1.53× across 59 cells where the coordinate method grouped successfully, with a minimum of 0.98×. In five cells it stopped over budget and used the existing fallback, with a median ratio of 1.05×. These subsets are defined by the probe, image rank and admission outcome. The other cells did not exercise direct indexing. On [the original regression seeds](index_recheck.csv) the 12-wire late-twelve probability-weighted batch fell from 0.910 to 0.855 ms. That is a small end-to-end change. No separate planner timer was used.

## One address across the boundary

The [final boundary panel](boundary_final.csv) varies the distinct count by one below and one above the allowance, plus the allowance itself. Place the rare keys early, late or in shuffled positions within a batch dominated by 32 frequent keys. All 54 cells on seeds 1141–1143 had the expected route. At 16 wires the allowance was 8,192 keys and each key had 16 paths. With rare keys early, the new method took 3.017 ms at the allowance and 7.297 ms one key above it. Sorting took 3.310 and 7.752 ms respectively. With rare keys late the over-budget case took 7.836 versus 7.659 ms for sorting. An early stop only saves scanning if the excess key appears early. The larger discontinuity comes from dispatch. A useful next experiment would force both solvers across that range while keeping the same chunk and memory limits.

All 108 final distribution decisions matched the independent forward-image calculation. Every output was checked against Qulacs. The maximum absolute complex error on the path route in that panel was 2.78 × 10⁻¹⁶. Coverage includes complete shuffled vectors and biased repeated queries. Sampling and snapshots remain on their existing implementations. This is a synthetic benchmark on one host.

## Reproduction

Follow the environment and worker build procedure in [COMPATIBILITY.md](COMPATIBILITY.md). In a disposable copy apply group_previous.patch for SORT. From copies of SORT apply group_hash.patch for HASH, group_cache.patch for BUCKET or group_index.patch for INDEX. Use current sources for NEW. Set the variables to the absolute worker paths. The setup and timing boundaries match the previous experiment.

```sh
python compatibility.py "$SORT" "$HASH" screen > dictionary_screen.csv
python compatibility.py "$SORT" "$INDEX" screen > index_screen.csv
python compatibility.py "$INDEX" "$BUCKET" screen > buckets_screen.csv
python compatibility.py "$SORT" "$BUCKET" group > group_confirm.csv
python compatibility.py "$SORT" "$BUCKET" confirm > group_recheck.csv
python grouping_boundary.py "$SORT" "$BUCKET" > group_boundary.csv
python compatibility.py "$SORT" "$INDEX" group > index_group_confirm.csv
python grouping_boundary.py "$SORT" "$INDEX" > index_boundary.csv
python compatibility.py "$SORT" "$NEW" final > index_final.csv
python compatibility.py "$SORT" "$NEW" confirm > index_recheck.csv
python grouping_boundary.py "$SORT" "$NEW" final > boundary_final.csv
python grouping_outlier.py "$SORT" "$NEW" > index_outlier.csv
python summarize_compatibility.py index_final.csv
python summarize_boundary.py boundary_final.csv
```

## Outlier and regression checks

The largest apparent slowdown in the distribution panel was on seed 1121, 16 wires, full input and probability-weighted queries. The probe did not select grouping, and both versions used Compact. The three-process medians were 7.395 and 10.674 ms. A [31-process recheck per version](index_outlier.csv) gave 8.190 and 7.687 ms, with interquartile ranges of 7.507–8.853 and 7.430–8.793 ms. The slowdown did not reproduce. These timings do not establish an improvement to that fallback.

The native release suite passed 587 tests including documentation tests with quadratic-stabilizer-index enabled. The WebAssembly library compiled. Focused tests enumerate all 524,288 addresses of a 19-wire example and verify that the 32 compatible ones occupy all 32 slots uniquely. They also check a surviving bit at position 62, dependent constraints, nonzero offsets and incompatible aliases both before and after the first compatible key. No dedicated sampling run or browser timing was made.

The [forced crossover sweep](CROSSOVER.md) tests the discontinuity and a table-based work estimate. To reproduce this earlier panel, first apply disable_extension.patch in all disposable copies.
