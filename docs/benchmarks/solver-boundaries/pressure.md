# Where the automatic solver still spends time

December 5, 2026. Three targeted replays on the M1 Max, using the local 0.4.5 development tree based on `d845f84` with uncommitted changes. These are different output requests. Compare within a row or workload family. The table identifies costs worth investigating and has no global simulator ranking.

| Request | Route | 1 worker ms | 4 workers ms | Peak MiB at 4 |
|---|---|---:|---:|---:|
| 128-wire chain gradient, 6 rounds | Canonical MPS | 76.33 | 75.05 | 25.27 |
| Same chain, 8 rounds | Canonical MPS | 1,052.31 | 855.87 | 70.98 |
| 128-wire ladder gradient, 4 rounds | Observable cones | 5.79 | 1.66 | 3.95 |
| Same ladder, 6 rounds | Canonical MPS | 602.85 | 546.17 | 49.38 |
| Shuffled 22-wire batch, seed 1206 | Blocks | 85.87 | 28.31 | 30.20 |
| Same family, seed 1209 | Blocks | 173.89 | 57.97 | 43.75 |
| Same family, seed 1210 | Blocks | 220.16 | 66.43 | 45.02 |

Gradients include all 192 terms and every independent parameter. Time per binding averages two bindings of a warmed plan, then takes the median across three processes. All output bits agreed across trials, worker counts and the separate instrumented run. The current one-worker eight-round profile attributes 397 ms per binding to pivoted factorization, 216 ms to moving the center, 56 ms to forming Q and 30 ms to sector QR. At four workers factorization falls to 255 ms and center movement takes 218 ms. An experiment reducing the number of factorizations could benefit both workloads. The six-round ladder spends 233 ms and 143 ms on factorization and center movement respectively at one worker. Profile times include instrumentation overhead.

The shuffled batch includes planning and 256 scattered amplitudes. Each case agreed with Qulacs 0.6.14 within 7.86e-18. The two formerly expensive compact fallbacks now use blocks in both builds. Ordered samples at three seeds and amplitude bytes agree across builds and worker counts. Timing excludes sampling. [Gradient trials](pressure.csv), [stage profile](profile.csv), [batch trials](shuffled.csv).

## Reducing the cost of a failed MPS trial

A 32-wire circuit creates eight Bell pairs after a prefix that hides known input bits. SWAP gates separate an increasing number of partners. The observed MPS trial accepts seven crossings and declines eight. The latter eventually runs grouped. An early change in the planner also rerouted the seven-pair case, changing its seeded samples. We discarded that approach.

| One-worker prefix | Separated pairs | Final state | Before / after ms | Before / after peak MiB |
|---|---:|---|---:|---:|
| Two H layers | 6 | MPS | 0.576 / 0.578 | 2.97 / 2.92 |
| Two H layers | 7 | MPS | 2.866 / 2.854 | 5.28 / 5.20 |
| Two H layers | 8 | Grouped | 30.252 / 10.801 | 9.55 / 5.23 |
| H, four S layers, H | 8 | Grouped | 29.896 / 10.751 | 7.33 / 5.23 |
| H, disjoint CX, H | 8 | Grouped | 30.087 / 10.662 | 9.30 / 5.22 |
| H, Rz(0.01), H | 8 | Budget error | 30.055 / 10.886 | 10.08 / 7.06 |
| Visible input bits | 8 | Grouped directly | 0.018 / 0.018 | 2.53 / 2.48 |

The solver can reject an oversized intermediate matrix before factorization. The top k squared singular values sum to at most k times the squared operator norm, bounded above by k times the largest absolute row sum times the largest absolute column sum. Using the sum of absolute real and imaginary parts further enlarges this bound. When the squared Frobenius norm exceeds twice this bound, even the best rank-k approximation would lose over half the weight. The code uses binary64 with this conservative margin and declines the trial. Inconclusive inputs take the usual QR and skip forming Q if the retained rank already exceeds the limit. Only the speculative trial uses this check. No bond is truncated to satisfy it. Earlier valid updates still cost time before rejection.

[Trials](rank.csv) give medians from three fresh processes with four measured evolutions after warmup. RSS is process high water. A separate verification run compared the plan, final representation, 768 complex amplitudes and 768 ordered shots per successful fixture byte for byte, including 1 and 4 workers for the hidden input. The address set includes all 256 supported strings of the ideal Bell fixtures and two negative controls per string. The tilted fixture uses the same probes without exhaustive coverage. Its eight-pair rejection retains the same location and message with a 4 MiB grouped storage allowance.

## Replay

Run `pressure_gradients.py` and `profile_pressure.py` with Python and NumPy. The latter instruments a temporary source copy. For the MPS comparison build the probe via `python compare_rank.py build /tmp/after` in this directory. Apply [the reverse patch](rank-baseline.patch) in a disposable copy of the same checkout and build to /tmp/before there. Run `python compare_rank.py /tmp/before/worker /tmp/after/worker`. For the shuffled replay use the [batch build instructions](../mixed-boundary/output-boundary.md) with these same two source trees, then call `compare_order_search.compare(before, after, cases=[("shuffled", i) for i in (1206,1209,1210)], rounds=3)` with OMP_NUM_THREADS=1.
