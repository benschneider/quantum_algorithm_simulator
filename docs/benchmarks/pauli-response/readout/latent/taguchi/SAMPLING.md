# Tuning the parity sampler with Taguchi arrays

2026-12-05. The [existing sampler](../OUTPUT.md) can draw from the individual factors, group them into aliases, or combine them into one output distribution. Here we tune the cost of preparation and repeated draws together. The new opt-in `ParitySampler::with_sampling_lookup(max_bytes, max_work, group_bits)` exposes the group width while keeping both existing lookup entry points at their original settings. Zero work disables whole-output combination. Zero group bits disables grouped lookup. The maximum group width is eight. A successful combined table is subject to the existing 65,536-state cap and the supplied byte and convolution limits. The byte allowance covers retained lookup payload. Scratch, source tables and process overhead are additional.

## Design

The [run matrix](sampling_matrix.csv) lists decoded controls, workload settings, seeds and run order. Method codes index the following levels from zero. The nine inner rows are (a,b,a+b mod 3). The three baselines are direct scalar sampling, original eight-bit grouped lookup with 1 MiB, and original combined lookup with 1 MiB and work allowance 2²⁶.

| Inner control | Low | Middle | High |
|---|---:|---:|---:|
| Maximum bits per grouped alias | 3 | 5 | 8 |
| Retained lookup allowance (KiB) | 4 | 64 | 1,024 |
| Combined convolution work allowance per requested shot | 0 | 32 | 512 |

Work is the number of existing bins times source bins charged at each convolution step. A limit proportional to planned shots lets a long stream pay for more setup. It is a coarse estimate because the number of draws saved per shot varies. When combination fails the grouped fallback uses the specified group width and byte allowance. With too little budget some factors remain scalar.

| Outer workload | Low | Middle | High |
|---|---|---|---|
| Circuit wires | 16 | 48 | 128 |
| Output rank | 6 | 10 | 14 |
| Shots | 32 | 512 | 8,192 |
| Source structure | Repeated single output masks | Scattered masks | Coupled pairs with scattered masks |

The first r wires supply independent unit masks. Additional wires contribute via CNOTs to one output or a random nonempty subset. Each wire has a random Ry rotation. The pairs add a ZY rotation on each pair before the encoding. All cases have 1% independent physical readout flips. The outer L9 uses columns a, b, a+b and a+2b modulo three. Confirmation repeats that array with fresh random circuits and adds a second L9 with the shot and structure columns shifted by one level modulo three. Each outer array covers every level pair. Together they cover 18 of the 81 possible workloads. The [screen](sampling_screen.csv) has two seeds (111,112), nine workloads, nine control combinations plus three baselines, and three fresh worker processes per cell. The [confirmation](sampling_confirm.csv) uses seeds 311 and 312, both outer arrays, all 27 control combinations and the baselines. Workload blocks and methods within blocks are randomized. A pilot on separate seeds suggested the best group width depended on workload and motivated testing a shot-specific forecast.

## Response and forecasts

Per cell we take the median of three preparation plus sampling times. Preparation includes parameter-dependent factor probabilities and optional lookup construction. Sampling includes a digest. Each response is divided by the original grouped time on the same circuit and shot count before computing the smaller-is-better score. Normalization prevents the longest streams from dominating the study. We fit additive level effects on the dB scale and compare their predictions with the measured baseline scores. The [frozen forecasts](sampling_forecast.csv) include one global choice and three choices stratified by shot count. These choices precede the confirmation run. Shot-specific selection is evaluated only at the tested counts. The small arrays alias interactions. There are just three outer cells per count in the screen, with two seeds each.

[Results](sampling_results.csv) include the RMS, geometric mean and worst runtime ratios over matched cells, geometric mean including circuit planning, retained bytes and peak RSS. [Individual workloads](sampling_cases.csv) report the shot-specific choice and fastest observed method. The fastest observed time is an optimistic reference selected from noisy timing estimates. The release workers run on an M1 Max with one numerical thread. Process startup, input parsing and post-timing diagnostic partition construction are excluded from times. Peak RSS is measured for the complete process including the diagnostic. The reported memory maximum is over per-cell medians. Some configurations execute the same path, so small differences can come from timing variation.

| Strategy | RMS ratio | Worst ratio | Geometric mean ratio with planning | Max lookup KiB | Max RSS MiB |
|---|---:|---:|---:|---:|---:|
| scalar | 3.894 | 7.164 | 2.117 | 0.0 | 3.05 |
| grouped | 1.000 | 1.000 | 1.000 | 73.3 | 3.27 |
| combined | 4.910 | 14.942 | 1.077 | 288.0 | 3.84 |
| 122 | 0.842 | 1.625 | 0.744 | 288.0 | 3.17 |
| 222 | 0.839 | 1.207 | 0.743 | 288.0 | 3.25 |
| by_shots | 0.737 | 1.256 | 0.707 | 73.3 | 3.25 |

The global forecast is 122 (five bits, 1 MiB, 512 work units per shot). The best measured fixed row is 222. The shot-specific forecast selects scalar at 32, row 122 at 512, and row 221 (eight bits, 1 MiB, 32 work units per shot) at 8,192. It has the best aggregate score on each confirmation array and wins against the original grouped lookup in 25/36 matched cases. The worst regression is 25.6% on a 128-wire, rank-ten paired case at 512 shots. There the combined table with a larger work allowance is faster than the selected strategy. At 32 shots the rank-six repeated 128-wire case is faster with a small combined table than scalar. A cost estimate using actual factor sizes, output rank and planned draws is a more promising next test than using the three shot counts as dispatch thresholds. These are offline choices, with no selector overhead included.

## Checks

Eighteen histograms across three 16-wire circuits, three group widths and two work limits agree with independent full Qulacs distributions with 1% noise. Each has 32,768 draws. The largest bin discrepancy used 43.4% of its conservative variance-dependent tolerance. Both legacy APIs produced identical sequences of 1,024 packed shots against a saved pre-change release worker on three structures, two widths and three memory allowances, giving 36 comparisons. A changed group width can change the seeded sequence. Within each configuration repeated runs must reproduce the digest and respect the byte allowance. Native and WebAssembly tests exercise the zero limits, widths above eight, grouped and combined lookups, histograms and legacy seeds. No production defaults changed.

Use the [worker build](../../reference/README.md#reproduce) and the Qulacs environment. The check command also takes a worker saved before the group-width change. The other commands regenerate the study without that binary.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
f="$p/taguchi_sampling.py"
"$QPY" "$f" check "$d/worker" "$OLD_WORKER"
"$QPY" "$f" design
"$QPY" "$f" screen "$d/worker"
"$QPY" "$f" forecast
"$QPY" "$f" confirm "$d/worker"
"$QPY" "$f" assess
```

The [cost-model follow-up](COST.md) predicts setup and draw costs and times the selection in Rust.
