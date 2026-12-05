# Restoring zero signs at the end of a packed real run

December 5, 2026, Apple M1 Max. After [batch layout reuse](../chemistry-readout/angle-batch.md), binding takes under 1% of the 60-orbital one-lane replay. We profiled the whole sequence of recorded angles with one active lane. A three-second macOS sample with a requested 1 ms interval had 2,199 samples on the active worker. The ordered sum of squares had 1,020 top frames (46.4%), Ry traversal 447 (20.3%) and CX traversal 349 (15.9%). The other pool threads mostly waited. These are sampling estimates. In the last frame, all 4,085 updates to the packed 12-wire factor targeted the highest local bit. The controls varied in stride.

## Restoring the signs on observation

The [packed representation](../../../crates/quantsim_core/src/core/grouped/real_run.rs) holds only the real components while processing sustained runs of H, Ry and CX on a joined factor. SWAP can relabel wires and leaves the packed values in place. Below 16 wires the ordinary update restores positive zeros before summing the squared amplitudes. This previously required a write to each value after every gate. Within a packed run the signs can be deferred. Squaring either sign of zero gives the same positive zero. For finite H and Ry coefficients, changing a zero sign preserves the bits of every nonzero product and sum. A product of zero can only change the sign of a zero contribution. When that contribution is added to a nonzero value the result is identical. Cancellation and underflow can produce new zeros, whose signs can remain internal. CX permutes the inputs. Division by the same positive norm preserves agreement on every nonzero value. By induction the ordered squared terms, the running sum and the pending divisor are identical at every gate.

The [norm](../../../crates/quantsim_core/src/core/grouped/mass.rs) can therefore read the values without restoring signs. A split probe restores the sign of each inspected value before dividing by the norm. On expansion the solver adds positive zero to the real component while writing it into the complex array, before any pending division. The order matters when a negative subnormal divided by a positive norm rounds to negative zero. A readout, gate outside the packed run or actual split sees the ordinary bits. At 16 wires and above the previous signed-zero convention stays unchanged. The 15-wire tiled path can omit the writes for packed real values too. The complex path and WebAssembly retain their existing arithmetic. The update introduces no allocation and leaves solver selection and worker thresholds intact.

## Choosing the block size

The [pilots](real-zeros-pilots.csv) use zero-based frames 0, 3, 5, 19, 23, 47, 72 and 73 from the captured 60-orbital frames. Each observation averages two one-lane full replays after a warmup. Four rounds shuffle build order using seed 311. Wider rounding checks with combined endpoint validation (b4 and b8 with the indicated block size) and fusing the low-half norm into the update of 64 or 256 pairs gave longer times. A count on the pilot inputs found only 8 out of 3,468,960 blocks of 32 where all terms were strictly below half the spacing at the incoming sum, and no entirely zero blocks. Sparsity is unlikely to help here.

The read-only 32-entry version (defer) improved 60.47 → 58.51 ms. We compared read-only blocks of 16, 24, 32, 48 and 64 (d16, d24, defer, d48 and d64). The 24-entry block was fastest on this host. In a separate matched pilot the original took 60.42 ms, the 24-entry block with the original writes took 59.32 ms, and deferring the writes with the 24-entry block took 56.28 ms. The change in block size applies to the serial packed norm on ARM with NEON. The existing endpoint certificate only accepts a block if its increment reproduces the ordered sum. Ambiguous blocks are replayed in order. Other architectures and larger factors keep the 32-entry block.

## Recorded H₂ frames

The [comparison](real-zeros-replay.csv) uses the same captured angles and layout reuse in both builds. Each cell times the complete batch of 67 or 74 frames, including binding and simulation with all padded amplitudes requested. It excludes Python, chemistry calculations, file I/O and worker startup. The eight-thread pool uses the indicated active cap. Times are medians of three shuffled rounds, each averaging two batches after a warmup, with a separate verification round. Peak is the largest simulator process RSS across the three timed rounds. The [driver](../chemistry-readout/compare_real_replay.py) checks full outputs against the captured reference.

| Orbitals | Active cap | Before → after (ms) | Time saved | Peak RSS (MiB) |
|---:|---:|---:|---:|---:|
| 28 | 1 | 82.07 → 78.94 | 3.8% | 5.72 → 5.62 |
| 28 | 4 | 24.84 → 23.76 | 4.3% | 8.36 → 8.27 |
| 28 | 8 | 14.64 → 14.29 | 2.4% | 11.98 → 11.53 |
| 60 | 1 | 737.36 → 681.57 | 7.6% | 10.59 → 10.36 |
| 60 | 4 | 207.29 → 192.41 | 7.2% | 16.12 → 16.55 |
| 60 | 8 | 110.31 → 103.01 | 6.6% | 25.09 → 24.19 |

## Transfer to general circuits

The [general comparison](real-zeros.csv) covers 50 circuit fixtures at five widths with one, two, four and eight workers. The real and negative-cosine families use seeds 53, 197 and 311. Mixed, phase interruption, relabeling and short real runs use seed 311. All have 150 gates after the connected prefix. The [driver](compare_wide_real.py) uses a verification round and three alternating timing rounds with one warmup per process, then 16 evolutions for widths through 12 and three for widths 15–16. Each cell is the median grouped evolution time across rounds and seeds in ms. Export and sampling are outside this timer.

| Wires | Family | One worker | Four workers |
|---:|---|---:|---:|
| 9 | mixed | 0.092 → 0.092 | 0.093 → 0.092 |
| 9 | negative | 0.088 → 0.085 | 0.088 → 0.085 |
| 9 | real | 0.088 → 0.085 | 0.088 → 0.085 |
| 10 | mixed | 0.147 → 0.147 | 0.147 → 0.148 |
| 10 | negative | 0.136 → 0.134 | 0.139 → 0.130 |
| 10 | real | 0.137 → 0.130 | 0.137 → 0.130 |
| 12 | mixed | 0.432 → 0.430 | 0.431 → 0.433 |
| 12 | negative | 0.405 → 0.379 | 0.406 → 0.380 |
| 12 | real | 0.404 → 0.380 | 0.404 → 0.379 |
| 15 | mixed | 3.287 → 3.301 | 2.071 → 2.073 |
| 15 | negative | 2.692 → 2.494 | 1.952 → 1.572 |
| 15 | real | 2.684 → 2.515 | 1.759 → 1.853 |
| 16 | mixed | 6.123 → 6.152 | 2.552 → 2.513 |
| 16 | negative | 5.150 → 5.132 | 2.747 → 2.752 |
| 16 | real | 4.912 → 4.913 | 2.564 → 2.532 |

The real and negative-cosine families improved on one worker at widths 9–15. The 12-wire real case saved 5.9% and the 15-wire real case saved 6.3%. Mixed controls remained near parity. At 15 wires with four workers the first real comparison was slower. A [longer repeat](real-zeros-repeat.csv) used seven shuffled rounds, three seeds, 12 timed calls per process and one warmup, with two and four workers. At four workers the real median improved 1.814 → 1.709 ms, winning 18/21 matched pairs, and the negative-cosine median improved 1.893 → 1.685 ms, winning 19/21. Both families won all 21 pairs at two workers. The initial slowdown did not persist. At 16 wires the numerical policy stays unchanged. Measurements near parity have limited precision, particularly on threaded runs.

## Live optimizer with three geometry workers

The [live comparison](real-zeros-live.csv) uses the same bounded integral mode, reusable layouts, angle workspaces and nine bond distances as the [existing runner](../chemistry-readout/workspace-loads.md). Each geometry worker has a persistent native process. The next trial within a geometry uses the previous output. Three paired runs alternate build order. Native time sums the public amplitude calls across processes. Ready time starts after worker initialization, and full time includes startup through receipt of the last result. Cells give medians in seconds and maximum aggregate RSS in MiB. Sampling at 10 ms can miss brief peaks and count shared pages repeatedly.

| Basis | Native calls (s) | Ready (s) | Full (s) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|
| cc-pvtz | 0.093 → 0.088 | 0.179 → 0.175 | 0.604 → 0.600 | 357.844 → 354.547 |
| cc-pvqz | 0.805 → 0.752 | 1.330 → 1.316 | 1.755 → 1.741 | 904.875 → 906.312 |

The optimizer, integral generation and startup account for most of the live time. The replay comparison isolates the simulator effect more directly. Peak memory depends on overlapping geometries and allocator behavior. The change requires no new state buffer.

## Verification and replay

For every worker count the grouped suite reproduced 1,039,360 complex amplitudes and 38,400 ordered shots across its 50 cases, checked by digest. H₂ full exports reproduced the 371,712 complex amplitudes in all 141 recorded trials. Each live pair of sweeps preserved those hashes and all 18 saved final energies exactly. The separate [shot check](../chemistry-readout/angle_batch_shots.rs) verified 108,288 ordered shots per cap against fresh single-worker layouts on the current build. The 440 native release tests included a new gate-by-gate comparison of packed and ordinary complex factors across negative rotations, a relabel, a probe and a return to complex arithmetic. It compares pending divisors and all expanded components bit for bit. The read-only norm test checks both the ordered sum and the stored input bits. The WebAssembly comparison verified 225 prefixes across five families. Clippy completed with 18 existing warnings.

Apply the [baseline patch](real-zeros-baseline.patch) to a separate copy of the current tree. Use the [angle capture and worker build](../chemistry-readout/angle-batch.md#agreement-and-replay) for both trees and the [wide worker build](wide-real.md#verification-and-replay) for the general suite. The portable comparison uses the [WebAssembly driver](compare_factors_web.cjs) with INCLUDE_PHASE=1. Use the chemistry environment for live runs and one worker binary per build.

```sh
b=docs/benchmarks/dense-crossover
h=docs/benchmarks/chemistry-readout
python "$h/compare_real_replay.py" /tmp/before-angle/worker /tmp/after-angle/worker /tmp/captured
python "$b/compare_wide_real.py" /tmp/before-wide/worker /tmp/after-wide/worker --real-zeros
H2_LOAD=1 H2_INTEGRALS=bounded python "$h/trial_sweep.py" /tmp/trial-workers 3
```
