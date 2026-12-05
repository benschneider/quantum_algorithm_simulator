# Normalizing on the next matrix read

The [two-column separability check](split-minors.md) subsequently enabled native division on load from nine wires. The measurements below describe the earlier 16-wire threshold.

December 5, 2026. The [exchange update](matrix-pairs.md#pairs-with-several-changing-bits) sped up MOVE and Sycamore but raised the one-worker, 16-wire matrix control from 16.86 to 17.52 ms. Moving the choice of arithmetic outside the loop for one-operand gates raised that control from 17.47 to 18.69 ms in a separate exploratory run. Rewriting complex multiplication as a sum of two scaled complex numbers also gave no consistent gain. The measurements below test a change that saves a pass over the factor.

## When can the division wait?

For each gate the grouped solver computes the original ordered norm. If the native factor has at least 16 wires and no immediate split check is needed, Quantsim can remember the factor slot and norm. The next pair update on that factor divides each complex input by the saved norm before multiplying it by a coefficient. This preserves the rounded division, including when the block is the identity. The divisor is consumed once. The original direct gate kernels already supported this. Now all recognized registry pairs use the same load routine. No new normalization buffer is allocated. [Factor lifecycle](../../../crates/quantsim_core/src/core/grouped.rs) · [Matrix update and tests](../../../crates/quantsim_core/src/core/grouped/matrix_pairs.rs)

| Next operation | Handling of the pending division |
|---|---|
| Pair update on the same factor | Divide on load before the first product |
| Matrix with multiple transition directions | Divide the factor before the full row calculation |
| Join or gate on another factor | Divide before the join or gate |
| Phase update or phase kickback | Divide before phase arithmetic |
| SWAP by relabeling or an exact no-op | Retain the divisor with its unchanged factor slot |
| Split check or public readout | Finish normalization before inspecting amplitudes |

The new tests check each intermediate factor against eager division after a wire relabel, identity power, inactive control, phase update, phase kickback, exchange and join. They also exercise full-matrix fallback with a pending divisor. A trial at nine wires showed no consistent benefit on smaller matrix controls. The native threshold remains 16 wires and WebAssembly keeps eager division.

## Recovering the 16-wire result

Three-way native comparison of the power-gate matrix fixture, in milliseconds. The first build pairs a single changing bit. The second also supports simultaneous flips. The third adds division on load to the second. Each row is a median across seeds 53, 197 and 311 and four rounds in alternating build order. One separate pass checks all output bytes by digest. [Samples](matrix-division-three.csv)

| Workers | One-bit pairs | Exchange pairs | Division on load |
|---:|---:|---:|---:|
| 1 | 16.843 | 17.471 | 15.338 |
| 2 | 12.795 | 12.839 | 11.238 |
| 4 | 16.238 | 16.463 | 12.641 |

## Mixed controls

Two-way sweep using the [same driver and protocol](matrix-pairs.md#native-exchange-sweep). Each cell gives the median grouped evolution time before and after in milliseconds, excluding construction, sampling and export. The final two-worker matrix results agree across these sweeps. An exploratory build measured 12.92 ms before and 13.37 ms after at two workers, so the gain is sensitive to build and run conditions. The 15-wire matrix control is below the division threshold. [All widths and seeds](matrix-division-native.csv)

| Fixture | Wires | 1 worker before / after (ms) | 2 workers before / after (ms) | 4 workers before / after (ms) |
|---|---:|---:|---:|---:|
| matrix | 15 | 9.557 / 9.470 | 9.564 / 9.469 | 9.553 / 9.468 |
| matrix | 16 | 17.490 / 15.302 | 12.784 / 11.230 | 16.392 / 12.570 |
| exchange | 16 | 14.719 / 12.814 | 11.895 / 9.738 | 14.779 / 12.457 |
| exchange | 18 | 54.554 / 49.107 | 37.452 / 35.316 | 25.797 / 22.686 |
| exchange | 20 | 215.337 / 191.524 | 150.279 / 131.449 | 91.725 / 71.002 |
| coupled | 16 | 14.844 / 12.265 | 11.907 / 9.596 | 14.977 / 12.825 |
| coupled | 18 | 54.705 / 47.714 | 37.660 / 34.420 | 26.483 / 22.976 |
| boundary | 16 | 8.329 / 8.108 | 7.840 / 7.353 | 11.407 / 11.252 |
| boundary | 20 | 126.017 / 125.093 | 103.581 / 98.584 | 66.124 / 63.383 |

The 57-circuit check reproduced all 10,073,136 complex amplitudes and 14,592 seeded shots by digest for each build with 1, 2 and 4 workers. Whole-process high-water RSS for the exchange family was about 34.9 MiB in both builds at one worker. At four workers the ranges were 35.2–39.1 MiB before and 37.1–39.1 MiB after. Two macOS wait4 samples per configuration with export disabled show similar memory use. [RSS samples](matrix-division-rss.csv)

## Portable and molecular controls

The Node 22.16.0 release modules reproduced all 189 prefix outputs including amplitudes and seeded shots. The WebAssembly path remains sequential and completes division after each gate. Its existing norm calculation restores the positive sign of zero, allowing the matrix update to skip a duplicate correction. Four internal matrix tests also passed in Node using a temporary test export, covering signed zeros, subnormals, permuted operands, and fallback. The timings below include construction, export and sampling on the 16-wire circuits. [Samples](matrix-division-browser.csv)

| Fixture | Before (ms) | After (ms) |
|---|---:|---:|
| matrix | 35.064 | 33.569 |
| exchange | 33.839 | 33.352 |
| coupled | 31.142 | 29.609 |
| boundary | 22.069 | 22.040 |

The [H₂ sweep](../chemistry-readout/trial-sweep.md#verification-and-replay) verified 371,712 complex amplitudes and all 18 final energies against the saved references at 1, 4 and 9 geometry workers. These preparations use the smaller Ry/CX path.

For replay, use the paired native and WebAssembly commands in the [previous comparison](matrix-pairs.md). The baseline uses its versions of grouped.rs, grouped/dense.rs and grouped/matrix_pairs.rs with the same other sources. The three-way comparison calls the paired driver's compare function with three labeled binaries and the matrix family. Native and portable workers were built in release mode on an Apple M1 Max. Worker timings depend on local load.
