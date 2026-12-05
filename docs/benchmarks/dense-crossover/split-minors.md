# Checking for a separable wire using two columns

The [later row comparison experiment](row-check.md) extends the minor check to the remainder after a successful split.

The [occupied region comparison](occupied-regions.md) covers the subsequent optimization for sparse factors when the two-column check is inconclusive. For replay from the later source, first apply its baseline patch in a separate copy.

December 5, 2026. A wire splits off a grouped state when one row of its two-row amplitude matrix is a complex multiple of the other. Quantsim uses the largest amplitude to choose the direction and multiplier, then requires the rounded products to reproduce every entry exactly. Finding that pivot scans the entire factor, even when the wire is entangled. The new check can prove that the scan would fail by comparing just two columns. It replaces the previous [phase quadrant check](../grouped-norm-split/README.md#where-the-time-went) and works for real amplitudes as well. [Implementation and tests](../../../crates/quantsim_core/src/core/grouped/split.rs)

For each wire in a factor of at least nine wires, start at column zero and probe up to 14 others. Replace an empty anchor when another column is available. Use the same rounded division as the full normalization for each inspected entry. If a minor contradicts proportionality for **every** wire, skip the full pivot scan. Any inconclusive wire triggers the original scan on the entire factor in its original order. The witness uses constant auxiliary storage. Addresses and the nine-wire cutoff affect cost only. Native pair updates can now defer division on factors of nine or more wires when the scan is unnecessary. This preserves the rounded division on the next read. The parallel division threshold remains 16 wires. WebAssembly still divides eagerly. [Division lifecycle](matrix-division.md#when-can-the-division-wait)

## Why a large minor rules out the original split

Write the two columns as (a,b) and (c,d). Let |z|₁ be the sum of absolute real and imaginary components. Define A=|a|₁, B=|b|₁, C=|c|₁, D=|d|₁. For a successful split in one orientation, b=fl(ar) and d=fl(cr) with the same stored complex multiplier r. The reverse orientation exchanges the rows. The following bounds assume finite normalized values, IEEE binary64 round-to-nearest and gradual underflow. They apply to the stored multiplier regardless of how it was computed.

* Put u=2⁻⁵³ and η=2⁻¹⁰⁷⁴. Each rounded real operation errs by at most u times the absolute exact result plus η/2. Four products and two sums in complex multiplication give |fl(ar)−ar|₁ ≤ 4u A|r|₁ + 6η. Since A|r|₁ ≤ 2|ar|₁ by the Euclidean norm identity, substituting |ar|₁ ≤ B + |fl(ar)−ar|₁ and rearranging bounds the error by 16u B + 12η. The second column has the same bound with D.
* In exact arithmetic ad−bc = a(d−cr)−c(b−ar). Its 1-norm is bounded by 16u(AD+BC) + 12η(A+C). The reverse orientation gives B+D in the additive term. Rounding the two cross products, their subtraction and the final 1-norm gives the conservative combined bound 64u(AD+BC) + 64η(1+A+B+C+D) in either orientation. The normalized amplitudes keep the products far below overflow.
* The implementation compares the computed minor with 10⁻¹² [(A+δ)(D+δ)+(B+δ)(C+δ)] with δ=10⁻¹⁵⁰. The relative coefficient exceeds 64u by over two orders of magnitude. The linear coefficients and constant term exceed 64η. The positive scale terms are normal before the final multiplication, and even the smallest final bound of about 2×10⁻³¹² is well above the subnormal rounding error. Rounding the scale therefore leaves ample margin. Only a strict excess rejects a wire. A tiny minor never authorizes a split. The existing exact comparison alone can detach a wire.

## H₂ stretch

Both builds use the same [reusable circuit layout and geometry queue](../chemistry-readout/trial-sweep.md). Before / after in seconds except peak RSS in MiB. Native time sums all public amplitude calls across workers. Full sweep is wall time including startup, integrals, trials and hashing. Times are means of two sweeps in opposite orders. Peak is the larger process-tree sum sampled every 10 ms, subject to shared-page double counting. All 371,712 complex amplitudes across 141 trials matched the saved digests for each configuration and all 18 energies were identical. Apple M1 Max, release builds. [Samples](minor-h2.csv)

| Orbitals | Workers | Native calls (s) | Ready (s) | Full sweep (s) | Peak (MiB) |
|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 0.144 / 0.123 | 0.478 / 0.466 | 0.865 / 0.972 | 138 / 137 |
| 28 | 5 | 0.160 / 0.137 | 0.139 / 0.140 | 0.569 / 0.579 | 608 / 613 |
| 28 | 9 | 0.172 / 0.147 | 0.104 / 0.102 | 0.602 / 0.605 | 1062 / 1062 |
| 60 | 1 | 1.702 / 1.308 | 4.370 / 3.961 | 4.752 / 4.339 | 480 / 481 |
| 60 | 5 | 1.855 / 1.447 | 1.183 / 1.128 | 1.615 / 1.565 | 2306 / 2305 |
| 60 | 9 | 1.962 / 1.556 | 0.857 / 0.768 | 1.359 / 1.260 | 4125 / 4136 |

The one-worker native calls took 23% less time at 60 orbitals, reducing full wall time by 0.413 s. At 28 orbitals, native calls improved at every worker count. Startup variation raised the one-worker full mean, with individual candidate runs of 1.108 and 0.836 s. The largest peak difference was 11 MiB.

## General circuit controls

Native grouped evolution in milliseconds, excluding construction, sampling and export. Medians across three seeds and four paired rounds with alternating build order. The 57 circuits yielded identical output digests for every build and worker count, covering 10,073,136 amplitudes and 14,592 seeded shots per configuration. [All native samples](minor-native.csv)

| Family | Wires | 1 worker | 2 workers | 4 workers |
|---|---:|---:|---:|---:|
| boundary | 12 | 0.717 / 0.622 | 0.731 / 0.630 | 0.733 / 0.631 |
| boundary | 15 | 5.233 / 4.306 | 5.233 / 4.295 | 5.229 / 4.313 |
| boundary | 16 | 8.121 / 7.934 | 7.431 / 7.303 | 11.227 / 10.771 |
| boundary | 17 | 16.022 / 15.312 | 14.632 / 14.231 | 17.932 / 17.733 |
| boundary | 18 | 31.783 / 31.179 | 25.054 / 24.606 | 20.401 / 20.388 |
| boundary | 20 | 124.277 / 125.810 | 98.528 / 97.457 | 65.489 / 62.663 |
| matrix | 10 | 0.421 / 0.399 | 0.423 / 0.390 | 0.422 / 0.391 |
| matrix | 12 | 1.323 / 1.226 | 1.327 / 1.210 | 1.323 / 1.213 |
| matrix | 15 | 9.463 / 8.500 | 9.501 / 8.465 | 9.479 / 8.478 |
| matrix | 16 | 15.329 / 15.247 | 11.224 / 11.232 | 12.509 / 12.284 |
| coupled | 4 | 0.037 / 0.034 | 0.037 / 0.035 | 0.038 / 0.034 |
| coupled | 10 | 0.367 / 0.330 | 0.370 / 0.333 | 0.372 / 0.329 |
| coupled | 16 | 12.241 / 12.158 | 9.536 / 9.463 | 12.576 / 12.148 |
| coupled | 18 | 47.711 / 47.574 | 34.480 / 34.074 | 22.965 / 22.570 |
| exchange | 10 | 0.373 / 0.312 | 0.372 / 0.314 | 0.377 / 0.312 |
| exchange | 12 | 1.188 / 0.981 | 1.209 / 0.982 | 1.210 / 0.983 |
| exchange | 16 | 12.848 / 12.696 | 9.784 / 9.666 | 12.143 / 11.923 |
| exchange | 18 | 49.268 / 47.993 | 35.082 / 34.326 | 22.201 / 21.748 |
| exchange | 20 | 191.388 / 188.388 | 131.744 / 129.771 | 71.152 / 70.482 |

WebAssembly in Node 22.16.0 includes construction, full export and 256 shots. All 189 prefixes matched byte for byte. The table gives median milliseconds at 16 wires. [Portable samples](minor-browser.csv)

| Family | Before / after (ms) |
|---|---:|
| boundary | 22.499 / 19.450 |
| matrix | 34.140 / 28.567 |
| coupled | 30.173 / 24.829 |
| exchange | 33.947 / 25.958 |

## Repeatedly releasing a wire

The [sparse control](release_wire.rs) joins a wire to an entangled factor, then detaches it with an inverse CX. It does this 12 times and measures the last two prefixes. Two populated addresses are either the ends of the array or offset by flipping every third target before fanout. The latter can leave all sampled columns empty. The runner checks the largest group size in each prefix and exports every amplitude and 256 ordered shots. One worker, four alternating runs. Median milliseconds of complete evolution over both prefix lengths. [Samples](minor-release.csv)

| Wires | Endpoints before / after (ms) | Offset before / after (ms) |
|---:|---:|---:|
| 9 | 0.113 / 0.083 | 0.081 / 0.084 |
| 12 | 0.835 / 0.477 | 0.594 / 0.597 |
| 16 | 15.981 / 8.176 | 13.097 / 13.095 |
| 18 | 70.481 / 34.965 | 45.269 / 45.906 |

The output digest matched for all 16 prefixes, including 1,329,152 complex amplitudes and 4,096 seeded shots. At 18 wires with endpoint support, the probe roughly halved evolution time. Moving the support away from the probes restored the full scan and its original cost. The probe can add overhead with no savings on these inputs. A future experiment could collect the first occupied addresses during an existing pass and test them as columns.

## Replay

Apply the [baseline patch](minor-baseline.patch) to a separate copy of the measured source tree to recover the previous quadrant probe and 16-wire threshold. Keep all other sources the same. Use the [native and portable commands](matrix-pairs.md) for the four general families. For the molecular comparison run the [trial driver](../chemistry-readout/trial-sweep.md#verification-and-replay) with counts 1, 5, 9 and repeat in reverse order, alternating builds. For the sparse control build release_wire.rs with the same native build helper as small_factors.rs. Set RAYON_NUM_THREADS=1. Supply an output path once per build and compare the exported files. Run without arguments for the four timed repetitions. Both exports had SHA-256 d5329a167372120b5362ac21f22617b4e1820f5d5e615fd09614da2b73f30e87.
