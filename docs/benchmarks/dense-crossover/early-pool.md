# Earlier parallel pair updates in grouped evolution

The [packed real norm comparison](real-zeros.md) measures deferred zero-sign restoration on general circuits, recorded H₂ frames and the live optimizer. Apply its baseline patch first to replay the earlier engine comparison.

The [batch scheduling comparison](batch-workers.md) rechecks the 16-wire timing and measures how eight workers can share independent evolutions.

December 5, 2026, Apple M1 Max. The 15-wire controls in the [previous comparison](pair-zeros.md) still ran sequentially with four workers. We tested the native scheduling decision separately from the numerical cutoff. The [scheduler](../../../crates/quantsim_core/src/core/grouped/schedule.rs) can now use a pool of two through four workers for pair updates on a 15-wire factor. The [tile kernel](../../../crates/quantsim_core/src/core/grouped/ordered_norm.rs) works on disjoint ranges, with the existing check for the ordered sum of squares. If the small-factor serial kernel adds positive zero to a component before squaring, the corresponding tile does so before its prediction. For matrix rows that already guarantee the correct zero sign, the tile skips those writes. This preserves the small-factor arithmetic, including the original timing of divisions and split checks.

An external caller enters the pool at a column boundary after the second 15-wire pair update in the evolution, provided at least six more columns remain. The count can span multiple groups. Inside a pool the kernel can parallelize the first eligible update. Six columns is a conservative heuristic tested on short tails. The remaining columns may act on other groups, and the heuristic does not estimate their work. The pool size check can initialize the default native pool. Factors of 16 wires or more retain their previous eligibility. WebAssembly remains sequential. The decision uses the current factor size even in a much wider register.

## Choosing the rule

The [initial pilot](early-pool-pilot.csv) used seed 311 at widths 13–16 and two, four and eight workers, with three rounds in shuffled build and case order and four timed evolutions per process after a warmup. At 13 wires the real and mixed circuits lost time even on two workers. At 14 wires the four-worker real case was close (1.34 → 1.28 ms). At 15 wires all three families improved with two and four workers. With eight workers the mixed circuit slowed from 3.24 to 3.74 ms. We retained the original schedule at 14 wires and in pools of five or more workers. The first candidate used a separate pass after the reduction to restore positive zeros, which slowed the 15-wire real circuit. Restoring them inside each tile kept the writes local. Separating the serial pair traversal into its own function recovered a 5% slowdown in single-worker matrix evolution seen in one intermediate build. With only two extra gates, an early handoff raised the four-worker median from 0.146 to 0.182 ms. That control motivated the remaining-column check.

## Matched results

The [measurements](early-pool.csv) compare two release builds of the same worker. Each process builds the circuit and warms up once, then times three full grouped evolutions. We use three measured rounds in alternating order, after a separate verification round. Times are medians over three seeds (53, 197, 311) and three rounds for each main 15-wire family. The tails use seed 311 and stop after the indicated number of additional gates. The controls at 14 and 16 wires also use seed 311. Timers exclude startup, export and shots. Peak RSS is measured before export. Pool initialization in a fresh process is outside these warm timings. No extra amplitude array is needed, although the worker pool and tile metadata consume memory.

| Family at 15 wires | 1 worker (ms) | 2 workers (ms) | 3 workers (ms) | 4 workers (ms) | 5 workers (ms) | 8 workers (ms) |
|---|---:|---:|---:|---:|---:|---:|
| coupled | 5.938 → 5.951 | 6.047 → 3.800 | 6.053 → 3.238 | 5.938 → 2.484 | 5.930 → 5.959 | 5.938 → 5.942 |
| exchange | 6.144 → 6.138 | 6.140 → 3.760 | 6.142 → 3.357 | 6.137 → 2.666 | 6.130 → 6.145 | 6.155 → 6.140 |
| matrix | 7.657 → 7.678 | 7.654 → 4.473 | 7.654 → 3.684 | 7.638 → 2.952 | 7.647 → 7.702 | 7.637 → 7.706 |
| mixed | 3.485 → 3.496 | 3.490 → 2.683 | 3.497 → 2.599 | 3.494 → 2.310 | 3.494 → 3.504 | 3.497 → 3.509 |
| negative | 2.733 → 2.731 | 2.734 → 2.212 | 2.734 → 2.030 | 2.729 → 1.904 | 2.734 → 2.730 | 2.732 → 2.722 |
| real | 2.733 → 2.732 | 2.737 → 2.202 | 2.733 → 2.020 | 2.740 → 1.950 | 2.741 → 2.724 | 2.732 → 2.734 |
| tail0 | 0.098 → 0.098 | 0.098 → 0.098 | 0.098 → 0.098 | 0.098 → 0.098 | 0.098 → 0.098 | 0.098 → 0.098 |
| tail1 | 0.120 → 0.121 | 0.120 → 0.120 | 0.120 → 0.120 | 0.120 → 0.120 | 0.120 → 0.120 | 0.120 → 0.120 |
| tail2 | 0.146 → 0.146 | 0.145 → 0.146 | 0.146 → 0.146 | 0.147 → 0.146 | 0.145 → 0.146 | 0.147 → 0.146 |
| tail8 | 0.303 → 0.303 | 0.303 → 0.285 | 0.302 → 0.281 | 0.302 → 0.264 | 0.303 → 0.308 | 0.303 → 0.307 |

All 162 matched timings on the six long 15-wire families with two, three or four workers improved. Four-worker speedups ranged from 1.41× (real) to 2.59× (matrix). The two-gate tail returned to 0.146 ms and the eight-gate tail benefited. On one, five and eight workers the median paired change on the long cases was below 0.2%. The four-worker median process peak increased from 3.27 to 3.88 MiB. At 14 wires the family medians changed by about 2% or less. At 16 wires some threaded controls were slower, with the eight-worker mixed case about 5% slower. There is only one seed at these neighboring widths. These are warm measurements on one host. The thresholds and differences near parity warrant retesting on other architectures.

## H₂ generation and worker loads

The 28- and 60-orbital stretches use 10 and 12 qubits for the padded pair coefficients. They parallelize across geometries, with the native and numerical libraries limited to one thread per worker. Each geometry worker owns a persistent simulator and reuses one [Ry/CX layout](../../../crates/quantsim_core/src/ry_preparation.rs) for all its trials. The angle buffers are optional. Each trial regenerates the state from the zero state. The [fresh check](early-pool-h2.csv) has one nine-distance sweep per cell and uses bounded integral generation. The [repeated study](../chemistry-readout/workspace-loads.md) has three matched repetitions for all three modes at every worker count. Generation lists the sum of angle preparation and binding time across workers. Ready and full are elapsed seconds, with startup included in full. Peak is aggregate RSS sampled every 10 ms, which can double-count shared pages and miss short peaks. Cores used is summed Python and native worker CPU time divided by ready time.

| Orbitals | Workers | Mode | Generation (ms) | Ready (s) | Full (s) | Peak (MiB) | Cores used | Trials per worker |
|---:|---:|---|---:|---:|---:|---:|---:|---|
| 28 | 1 | rebuild | 15.47 | 0.462 | 1.109 | 133 | 1.00 | 67 |
| 60 | 1 | rebuild | 53.76 | 3.251 | 3.642 | 316 | 1.06 | 74 |
| 28 | 1 | cached | 6.30 | 0.419 | 0.796 | 133 | 1.01 | 67 |
| 60 | 1 | cached | 19.04 | 3.224 | 3.601 | 316 | 1.06 | 74 |
| 28 | 1 | workspace | 3.04 | 0.416 | 0.796 | 133 | 1.01 | 67 |
| 60 | 1 | workspace | 13.18 | 3.207 | 3.584 | 316 | 1.05 | 74 |
| 28 | 3 | workspace | 4.05 | 0.172 | 0.595 | 354 | 3.00 | 22/22/23 |
| 60 | 3 | workspace | 14.32 | 1.321 | 1.745 | 903 | 3.02 | 25/25/24 |
| 28 | 5 | workspace | 4.16 | 0.122 | 0.550 | 585 | 4.50 | 15/15/8/15/14 |
| 60 | 5 | workspace | 15.41 | 0.914 | 1.342 | 1479 | 4.73 | 17/17/9/16/15 |
| 28 | 9 | workspace | 5.38 | 0.096 | 0.591 | 1017 | 8.11 | 8/8/8/8/7/7/7/7/7 |
| 60 | 9 | workspace | 20.83 | 0.759 | 1.252 | 2637 | 7.41 | 9/9/9/8/8/8/8/8/7 |

Rebuild constructs the circuit each time. Cached reuses the layout, and workspace reuses both layout and angle buffers. Each pair of sweeps reproduced the reference digests of all 371,712 padded complex amplitudes across 141 trials. All 18 final energies matched the saved values exactly. The comparison to [saved full CI](../chemistry-readout/trial-reference.csv) checks numerical agreement within the same orbital basis. The 15-wire change has no direct effect on the H₂ scheduling policy.

## Verification and replay

The grouped digest covers all amplitudes and 256 ordered shots for each of seeds 42, 159 and 1027. Each worker count reproduced the same bytes across both builds for 34 circuits, totaling 1,212,416 complex amplitudes and 26,112 shots per build and worker count. The release core suite passed 434 tests, including the tile selection and zero-sign regression at three strides. The browser comparison reproduced 225 prefixes across five families. Two angle workspace tests passed.

Apply the [baseline patch](early-pool-baseline.patch) to a separate copy of this source. Build a worker in each tree using the [existing instructions](wide-real.md#verification-and-replay) with separate build directories. To repeat the H₂ check, use the [chemistry environment](../chemistry-readout/workspace-sweep.md#checks-and-replay).

```sh
b=docs/benchmarks/dense-crossover
python3 "$b/compare_wide_real.py" /tmp/before/worker /tmp/after/worker --early-pool
h=docs/benchmarks/chemistry-readout
python "$h/trial_sweep.py" build /tmp/h2-workers
H2_LOAD=1 H2_INTEGRALS=bounded python "$h/trial_sweep.py" /tmp/h2-workers rebuild:1 cached:1 workspace:1 workspace:3 workspace:5 workspace:9
```
