# How much work does a batch actually request?

2026-12-05 · Follow-up to the [conditional path sum](PATHS.md). The previous selector counted every requested output against the work budget. The kernel already knew which outputs must have zero amplitude. We now let that information affect admission and reuse results when a batch contains many identical compatible addresses.

## Two ways to count the paths

The native kernel works backward. It fixes an output, uses equations from the product input to eliminate internal bits, then checks the remaining equations on the requested address. An independent [forward calculation](compatibility.py) starts from k freely varying bits of a product input and introduces m independent binary choices for subsequent mixing gates and Toffoli targets. It temporarily allows both flips of a Toffoli target. The native factors enforce the actual control condition later. All output bits in this relaxed model are affine functions of k + m bits.

If the linear part of that map has rank d, its image has 2ᵈ addresses. Each address in that image has exactly 2^(k + m − d) preimages because any two solutions differ by a vector in the kernel. Addresses outside the image have none. This is rank–nullity over GF(2). The image is an envelope of possible outputs. Toffoli predicates, zero gate entries and cancellation may still give zero inside it. The independent check constructs the entire image only for the benchmark. Production evaluates residual parity checks on demand.

For U distinct requested addresses inside the image, U × 2^(k + m − d) bounds the number of path contributions after grouping. A complete vector has 2^(k + m) such contributions before the other predicates, regardless of the output rank. This identity describes enumeration work. It excludes table evaluation cost, scanning requests and writing outputs. It is neither an entropy measure nor a lower bound for simulation in another representation.

## Admission and reuse

The [earlier limits](PATHS.md) on introduced and free bits and total path work remain. For an ungrouped batch that would exceed the work allowance, count compatible requests and decline immediately on crossing the limit. This scan is bounded at 1,048,576 requests. Pack compatible addresses into chunks without leaving gaps between chunks of original requests. All other outputs remain exactly zero.

For 1,024–65,536 requests a deterministic probe samples one position per stratum across 256 strata. If the compatible sample contains at least 16 duplicate occurrences, sort compatible (address, position) pairs, apply the budget to the exact group count, compute once per group and restore the original order. The pairs take up to 1 MiB of payload on 64-bit hosts. The probe can miss repeats or suggest a sort that fails admission. It never decides that two different addresses are equal. The thresholds are pilot settings. No sampler, reusable state or snapshot API changed.

## Results

The [reused panel](filter_confirm.csv) checks filtering alone on the previous seeds. For the 16-wire late case and complete ordered readout the median fell from 14.916 to 0.681 ms. The [distribution screen](compatibility_screen.csv) varies only the requested addresses within each circuit. The [reuse screen](reuse_screen.csv) compares grouping with filtering alone. Both screens used seeds 1001–1002. The [confirmation](compatibility_confirm.csv) compares previous automatic selection from PATHS.md with the combined change on seeds 1021–1023. All versions were interleaved in random order within each panel, three fresh processes per case.

| Wires | Circuit | Queries | Previous ms | Current ms | Peak RSS MiB, previous / current |
|---:|---|---|---:|---:|---:|
| 16 | Twelve late gates | Uniform | 13.230 | 2.470 | 10.48 / 7.88 |
| 16 | Same | Probability-weighted | 12.828 | 1.383 | 10.45 / 8.23 |
| 16 | Same | Repeated | 12.913 | 0.893 | 10.47 / 7.84 |
| 20 | Four scattered gates, full input | Uniform | 13.752 | 13.611 | 8.03 / 7.95 |
| 20 | Same | Repeated | 12.445 | 0.877 | 8.05 / 7.97 |
| 12 | Twelve late gates | Probability-weighted | 0.845 | 0.912 | 3.52 / 3.52 |

The table uses 65,536 addresses at 16 and 20 wires, 4,096 at 12 wires. Uniform draws are without replacement, probability-weighted draws with replacement, and repeated draws cycle 32 probability-weighted draws. For the first three rows on seed 1021 the forward image has rank 14 and each compatible output has eight candidate paths. The three distributions request 16,384, 3,234 and 32 distinct compatible addresses respectively. The output length stays the same. The 12-wire slowdown shows the cost of planning when grouping cannot bring the batch within budget. The worst individual seed median was 9.25% slower in the 12-wire full-input probability-weighted case. Short timings can vary substantially. These are synthetic distributions with three seeds.

The forward image and probe predicted all 108 confirmation decisions. Qulacs gave exact zero outside the image for every circuit. Every requested complex amplitude was compared to Qulacs, with a largest absolute error of 2.71 × 10⁻¹⁶ or less on the constrained path. Both versions included planning and retrieval in the timer. Fixture parsing and serialization were excluded. Peak RSS includes loading. The reference is outside the worker.

## Reproduction

Use the environment and build instructions in [PATHS.md](PATHS.md). In separate disposable copies, apply disable_compatibility.patch for OLD or filter_only.patch for FILTER from the repository root. Build NEW from the unmodified sources. Set the variables to absolute worker paths. The current distribution script adds a diagnostic costed column to the older screens.

```sh
python paths_transfer.py "$OLD" "$FILTER" confirm > filter_confirm.csv
python compatibility.py "$OLD" "$FILTER" screen > compatibility_screen.csv
python compatibility.py "$FILTER" "$NEW" screen > reuse_screen.csv
python compatibility.py "$OLD" "$NEW" confirm > compatibility_confirm.csv
python summarize_compatibility.py compatibility_screen.csv reuse_screen.csv compatibility_confirm.csv
```

The [coordinate indexing follow-up](COORDINATES.md) tests early rejection and direct grouping. To reproduce this earlier panel, first apply group_previous.patch in all disposable copies.
