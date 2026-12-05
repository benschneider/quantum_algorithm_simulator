# Timing a small part of a contraction near the crossover

The [static block selector](block-selection.md) estimates costs from the contraction order and the actual requested addresses. This experiment keeps that decision when one estimated time is more than 1.5 times the other. Within that band it tries actual contractions from the first eight requested addresses, in their original order. Each experiment runs the chosen backend and returns the requested amplitudes.

The pilot targets the smaller of 20 ms and 2.5% of the cheaper estimated runtime. It checks the clock between contractions. NumPy cannot interrupt a kernel once it has started, so an individual call may exceed that target. The evaluator reuses completed addresses and intermediate tensors eligible for the plan's cache when blocks win. When dense wins it releases the probe cache. The timing model weights each sampled contraction by the number of times the batch needs it. An uncovered shape retains its static estimate. A single observation of a recurring shape is averaged with that estimate. Further observations separate the cold call from subsequent warm calls. To change routes, the pilot must cover at least half the estimated work and predict an advantage outside a 5% band around the dense estimate.

The first experiment corrected the 20-wire seed-311 decision but spent 30.4 ms probing 4,096 clustered queries without changing routes. On the five fresh cases in that experiment the sum of median times was 3,853 ms for static selection and 3,860 ms with the pilot. Its first native execution included a cold process launch. [First-pass data](probe-trials.csv)

The second version checks the planned first address before launching any timed contractions. It stops its cost simulation where the next kernel would consume over one quarter of the target or half the remaining time. If the reachable nodes account for less than half of estimated batch work, it keeps the original choice immediately. An admitted pilot applies the same reserve before each kernel using estimated or recently observed costs. This keeps the probe small on layouts whose expensive work can only be reached after a large setup contraction. [Probe and precheck](probe_select.py)

## Matched validation

The guarded comparison warms the newly linked native executable once. Each input then runs in four rotated sets of fresh, single-worker processes: forced blocks, forced affine-to-dense, static selection, and selection with the guarded probe. Times include planning, probing, discarded work and any native child launch. Block output file writing and Python interpreter startup are outside the timer. The runner checks every requested complex amplitude against Qulacs and compares both selectors bit for bit against the forced route they actually executed. This benchmark covers indexed amplitudes. It does not exercise sampling or change the production dispatcher. [Driver](probe_trials.py) · [Guarded trials](guarded-trials.csv)

| Qubits | Rounds | Circuit seed | Queries | Static ms | Guarded ms | Forced blocks ms | Forced dense ms | Pilot / precheck ms |
|---:|---:|---:|---|---:|---:|---:|---:|---:|
| 20 | 5 | 311 | 256 scattered | 423.9 | 327.6 | 421.6 | 313.5 | 5.33 |
| 22 | 5 | 53 | 4096 clustered | 1,360.4 | 1,360.2 | 1,177.1 | 1,337.6 | 0.06 |
| 22 | 1 | 53 | 256 scattered | 11.1 | 11.1 | 11.1 | 295.4 | 0.00 |
| 22 | 5 | 53 | 1 scattered | 16.7 | 16.7 | 16.7 | 1,345.5 | 0.00 |
| 22 | 5 | 311 | 256 scattered | 1,352.0 | 1,345.6 | 2,687.1 | 1,332.9 | 0.00 |
| 20 | 5 | 619 | 256 scattered | 255.9 | 256.5 | 256.3 | 308.8 | 6.24 |
| 22 | 5 | 619 | 256 scattered | 569.5 | 572.7 | 569.1 | 1,345.1 | 0.00 |
| 20 | 5 | 947 | 256 scattered | 321.7 | 321.9 | 2,167.4 | 310.1 | 0.00 |
| 22 | 5 | 947 | 256 scattered | 1,344.0 | 1,345.2 | 17,236.6 | 1,334.8 | 0.00 |
| 22 | 5 | 947 | 1024 clustered | 1,346.5 | 1,346.3 | 1,346.8 | 1,351.3 | 0.05 |
| 20 | 5 | 12011 | 256 scattered | 320.8 | 321.9 | 598.3 | 309.2 | 0.00 |
| 22 | 5 | 12011 | 256 scattered | 1,361.6 | 1,358.0 | 6,878.4 | 1,341.1 | 0.00 |
| 20 | 5 | 17027 | 256 scattered | 219.7 | 218.8 | 219.3 | 310.2 | 0.00 |
| 22 | 5 | 17027 | 256 scattered | 1,348.5 | 1,347.4 | 73,620.6 | 1,340.5 | 0.00 |
| 22 | 5 | 17027 | 1024 clustered | 1,342.3 | 1,361.4 | 3,969.3 | 1,332.6 | 0.00 |
| 20 | 5 | 19114 | 256 scattered | 422.6 | 423.0 | 422.3 | 310.7 | 0.06 |
| 20 | 5 | 19118 | 256 scattered | 210.9 | 209.4 | 209.5 | 313.9 | 0.06 |
| 22 | 5 | 53 | 256 scattered | 1,089.8 | 1,085.9 | 1,087.0 | 1,339.3 | 17.34 |
| 22 | 5 | 197 | 256 scattered | 887.3 | 887.7 | 885.9 | 1,337.3 | 0.00 |

Of the guarded validation cases, five used seeds 12011 and 17027 that were untouched when the precheck was frozen. All five lay outside the static crossover band. Two additional in-band cases were selected in increasing seed order using static estimates alone. On those two, the precheck found insufficient reachable work before a large contraction and skipped the pilot. Consequently all seven fresh cases used exactly the static route. The probe did not correct the 20-wire seed-19114 miss (423 ms with blocks, 311 ms forced dense). The two selectors each chose the faster forced route on six of the seven cases. Differences on identical bypass routes can reflect timing variability.

Counting each of those seven cases once, the sums of per-case median end-to-end times were 5.226 s static and 5.240 s guarded. Summed excess time over the faster forced median, clamping negative differences to zero per case, was 163 ms static and 178 ms guarded. These case weights describe the validation set; deployment traffic could have a different mix.

## Fresh cases that admitted the timing probe

A separate prospective check took the first three 20-wire seeds from 23000 through 23200 whose static ratio was in band and whose precheck admitted a pilot. Each circuit had five mixed rounds and 256 scattered queries. The screening used no measured route times. All three exercised the guarded contractions in all four trials. [Eligible-case trials](eligible-trials.csv)

| Seed | Faster forced route | Static choice, total ms | Guarded choice, total ms | Forced blocks ms | Forced dense ms |
|---:|---|---:|---:|---:|---:|
| 23000 | blocks | affine, 319.8 | affine, 333.3 | 273.9 | 308.0 |
| 23007 | affine | affine, 320.6 | affine, 326.8 | 390.3 | 309.2 |
| 23015 | blocks | blocks, 277.3 | affine, 328.3 | 279.4 | 309.7 |

The guard corrected none of these three choices. On seed 23015 each pilot projected more remaining time for blocks than dense; the forced block run was actually faster. All four guarded trials switched away from the faster route. Compared with static, the sum of the three median runtimes increased by 70.7 ms. Excess time over the faster forced medians increased from 57.3 ms to 125.9 ms. The original static rule remains the default in the benchmark selector; the timed override is available for explicit experiments.

Across the three phases (160, 304 and 48 timed runs), both automatic modes reproduced their chosen reference route bit for bit in every paired trial. Maximum absolute amplitude error across all runs was 1.8e-17 for blocks and 2.45e-09 for the f32 handoff versus Qulacs. A separate deterministic check covers resuming after completed addresses, interruption within the first address, duplicate queries and the guard's early stop. [Reuse tests](test_probe_select.py)

Replay with the NumPy/Qulacs environment. Each timing run compiles the native release worker from the local core.

```sh
python docs/benchmarks/mixed-boundary/probe_trials.py /tmp/probe-trials.csv
python docs/benchmarks/mixed-boundary/probe_trials.py --guarded /tmp/guarded-trials.csv
python docs/benchmarks/mixed-boundary/probe_trials.py --eligible /tmp/eligible-trials.csv
python docs/benchmarks/mixed-boundary/test_probe_select.py
```
