# Eight-worker grouped evolution and Qiskit Aer

December 3, 2026, Apple M1 Max. Computing a tile’s mass and rounding behavior on the worker that applied its gate reduced total runtime by 25–29% on three 22-qubit long-range Rx/Ry/CX circuits. Quantsim took 1.78–2.10 times the runtime of Qiskit Aer 0.18.4 with fusion enabled. The change closed 44% of the elapsed-time gap on each circuit. [Matched trials](fused-transfer-trials.csv)

| Circuit seed | Previous Quantsim | Gate + tile mass | Gate + mass and predicted rounding | Aer, fusion on | Quantsim / Aer runtime | Peak MiB, updated Quantsim / Aer |
|---:|---:|---:|---:|---:|---:|---:|
| 53 | 476.08 ms | 431.94 ms | 352.55 ms | 197.07 ms | 1.79× | 83.64 / 140.30 |
| 103 | 474.83 ms | 441.77 ms | 353.90 ms | 198.91 ms | 1.78× | 87.44 / 140.38 |
| 197 | 568.11 ms | 506.25 ms | 403.93 ms | 192.00 ms | 2.10× | 84.47 / 140.28 |

Each cell is the median of five fresh processes, interleaving methods and circuit seeds. Each simulator applied eight rounds and returned 256 complex amplitudes and three wire probabilities. Timing begins after circuit construction and includes state preparation, evolution and the specified readout. RSS covers the whole process, including Python for Aer. The prepared-state CDF shot index was idle. Aer reported eight state-update workers and successful fusion on all enabled runs. Quantsim used eight Rayon workers and automatic grouped selection throughout. The updated method took less time than the previous core in 15/15 pairs, and less than gate + tile mass in 14/15. The initial tile-mass experiment also measured a one-worker control. [Initial trials](fused-trials.csv)

At one worker the original ordered summation path runs. Five fresh paired runs at seed 53 took 1,117.05 ms before and 1,125.89 ms after (+0.8%). Every run reproduced the same printed readout. [One-worker trials](fused-serial.csv)

## What the two optimizations change

The first variant updates a tile's amplitudes, then immediately computes its mass on the same worker. The second also predicts the exponent of the cumulative mass entering the tile and measures how additions round from even and odd starting mantissas. Measured masses identify tiles needing a different exponent, which workers recompute in parallel. The final ordered pass replays a tile from its true starting sum whenever its rounding result cannot be translated exactly.

On seed 53, disabling Aer’s own gate fusion increased its median from 197.07 ms to 258.46 ms. Enabling fusion saved 61.39 ms, or 23.8% of the disabled runtime. Aer reported eight state-update workers in both cases. The updated Quantsim took 1.36 times the fusion-disabled Aer runtime on this circuit. Across all matched Aer runs, the largest probed complex-amplitude difference from Quantsim was 3.31 × 10⁻¹⁰ or less, and the largest wire-probability difference was 1.91 × 10⁻⁸ or less. [Fusion metadata and readout comparisons](fused-transfer-trials.csv)

Both Quantsim variants matched the previous core byte for byte on all 12,582,912 complex amplitudes, 66 wire probabilities and their group wire orders, and 9,216 ordered shots across sampling seeds 42, 53 and 314159. Each vector hash also matched the recorded 0.4.5 reference. [Tile mass checks](fused-checks.csv) · [Predicted rounding checks](fused-transfer-checks.csv)

## Concentrated probability controls

An isolated 22-qubit CX gate alternated the same state between two permutations. Each timed observation covered six operations. Medians below use seven observations per method and shape after one warmup. Every norm matched sequential binary64 accumulation, and six updates restored the starting vector. Target bits 3 and 20 exercise within-tile and across-tile updates. [Control trials, where methods 0, 1 and 2 follow table order](fused-skew.csv)

| Input weight distribution | Target bit | Previous | Gate + tile mass | Gate + mass and predicted rounding |
|---|---:|---:|---:|---:|
| Concentrated in first 1/64 | 3 | 1.656 ms | 1.549 ms | 1.572 ms |
| Concentrated in first 1/64 | 20 | 1.692 ms | 1.589 ms | 1.592 ms |
| Only last 1/16 populated | 3 | 1.150 ms | 1.028 ms | 1.014 ms |
| Only last 1/16 populated | 20 | 1.174 ms | 1.039 ms | 1.039 ms |

## Replay

Use a separate macOS checkout containing tag v0.4.5 with an offline Cargo cache, the Aer environment under `target/qedc-env`, and Python 3.12 or later. The two small archives reconstruct fixtures, workers and all three tested source snapshots. The trial scripts write fresh CSV files under `target/grouped-fused-bench`. [Fixture and worker archive](replay.tar.gz) · [Source patches and trial scripts](fused-replay.tar.gz)

```sh
tar -xzf docs/benchmarks/grouped-norm-split/replay.tar.gz
tar -xzf docs/benchmarks/grouped-norm-split/fused-replay.tar.gz
bench=target/grouped-fused-bench
python3 "$bench/prepare.py"
for method in baseline fused transfer; do
  python3 "$bench/build.py" "$method"
  python3 "$bench/verification.py" "$method"
done
python3 "$bench/trials.py"
python3 "$bench/transfer-trials.py"
python3 "$bench/serial.py"
python3 "$bench/micro-build.py"
"$bench/transfer/micro-test"
"$bench/transfer/micro" > "$bench/skew-cx.csv"
```
