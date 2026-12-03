# Eight-worker comparison with Qiskit Aer on 22-qubit rotations and CX

December 3, 2026, Apple M1 Max. The updated grouped path took 155–179 ms across the three development circuits. Qiskit Aer 0.18.4 took 213–226 ms with its default gate fusion. Quantsim finished first in all 21 paired runs. These figures cover eight rounds of long-range Rx/Ry/CX, including evolution, 256 queried complex amplitudes and three wire probabilities. [Raw matched timings](chase-final-trials.csv)

| Seed | Prior Quantsim, ms | Updated Quantsim, ms | Aer default, ms | Quantsim / Aer runtime | Peak RSS MiB, Quantsim / Aer | Min–max ms, Quantsim / Aer |
|---|---|---|---|---|---|---|
| 53 | 265.83 | 155.17 | 214.00 | 0.725× | 83.77 / 140.41 | 147.63–176.73 / 204.65–227.54 |
| 103 | 269.26 | 159.12 | 213.01 | 0.747× | 87.80 / 140.36 | 157.76–173.89 / 207.51–239.79 |
| 197 | 294.74 | 179.09 | 226.06 | 0.792× | 84.50 / 140.47 | 172.62–186.23 / 208.90–256.49 |

Medians use seven fresh processes per simulator and seed in rotating order. Quantsim selected the grouped route automatically. Aer used its CPU statevector simulator in double precision, reported eight state-update workers and confirmed gate fusion. Both compute timers start after circuit construction. Peak RSS covers the whole process and includes Python for Aer. At one worker on seed 53, the median was 1,047.37 ms before and 1,048.49 ms after. [One-worker control](chase-final-serial.csv)

## Aer fusion sweep and confirmation

The maximum number of qubits in an Aer fused gate was swept from two through six with three fresh processes per width and circuit. The default setting reported five, so its explicit five-qubit run repeats the same setting. These exploratory medians were used to pick a width for each seed. [Fusion widths and metadata](chase-aer-sweep.csv)

| Seed | Default, ms | 2, ms | 3, ms | 4, ms | 5, ms | 6, ms |
|---|---|---|---|---|---|---|
| 53 | 212.75 | 224.47 | 216.58 | 217.48 | 205.38 | 219.59 |
| 103 | 209.58 | 214.85 | 206.65 | 237.63 | 234.15 | 222.96 |
| 197 | 229.55 | 204.99 | 214.25 | 220.51 | 216.80 | 213.41 |

Five fresh interleaved trials then compared Quantsim with the selected Aer width for each seed. Quantsim had a lower elapsed time in every pair. Seed 313 was held out throughout Quantsim and Aer tuning. Its comparison used the globally selected Aer width, three, which minimized the sum of the three development-seed medians. The default Aer control on 313 took 196.92 ms. Its five runs also all took longer than the corresponding Quantsim run. [Confirmation trials](chase-aer-confirm.csv) · [Held-out circuit](chase-holdout.csv)

| Seed | Aer fusion width | Quantsim, ms | Aer, ms | Lower Quantsim elapsed time | Min–max ms, Quantsim / Aer | Peak RSS MiB, Quantsim / Aer |
|---|---|---|---|---|---|---|
| 53 | 5 | 149.38 | 208.95 | 28.5% | 143.60–153.37 / 190.47–221.24 | 83.88 / 140.31 |
| 103 | 3 | 162.70 | 200.97 | 19.0% | 151.18–183.41 / 198.60–218.23 | 87.83 / 140.34 |
| 197 | 2 | 175.20 | 212.66 | 17.6% | 168.87–180.37 / 191.54–268.65 | 84.62 / 140.36 |
| 313 | 3 | 164.68 | 196.29 | 16.1% | 164.23–166.85 / 195.99–204.60 | 67.86 / 140.31 |

## Where the time went

Instrumentation on the prior implementation measured the following medians in milliseconds over three processes per seed. Gate and prediction share one parallel pass. The last two columns sum elapsed time over parallel worker tasks and can exceed wall time. Probes from the instrumented workers matched the ordinary ones. On seed 53, 17,241 of 88,704 tiles needed a different exponent and 1,597 needed exact replay. [Stage counters](chase-profile.csv)

| Seed | Evolution | Readout | Gate and prediction | Repair estimates | Apply and replay | Gate, summed worker ms | Prediction, summed worker ms |
|---|---|---|---|---|---|---|---|
| 53 | 243.1 | 19.7 | 177.0 | 32.8 | 15.2 | 507.6 | 729.8 |
| 103 | 250.8 | 19.7 | 173.4 | 30.1 | 15.3 | 488.0 | 719.3 |
| 197 | 276.5 | 19.8 | 203.3 | 30.3 | 17.8 | 583.4 | 841.5 |

The selected path predicts a tile’s cumulative probability from its previous exact prefix. Four independent even/odd accumulators certify when positive squared magnitudes can be combined in parallel with the same ordered rounding. Tiles with ties or invalid estimates retain the existing exact fallback. Two-factor joins now form their tensor product directly in the reserved storage. Large single-wire marginal queries use parallel sums with an error bound and return the public f32 only when rounding is unambiguous. The ordered reduction handles an ambiguous result.

Screening interleaved three runs per seed. Across combined tile widths of 1,024, 2,048, 4,096 and 8,192 amplitudes, 1,024 had the lowest median for each seed. A separate comparison against 512 gave medians of 143.22 / 150.86, 156.30 / 158.88 and 173.51 / 177.80 ms for 1,024 / 512 respectively. The four primary tile widths matched the full-state checks. Constant low-stride loops gave mixed results. Two experimental division algorithms took longer than the prior path and were dropped. The seven-trial table measures the final integrated source independently of these screening trials. [Screening runs](chase-screen.csv) · [Tile verification](chase-tile-checks.csv)

A separate 22-wire CX control checked dense amplitudes, mass concentrated at low addresses and mass confined to the final 1/16 of addresses. Both low and high target strides improved across all three shapes. Every gate's squared norm matched the sequential fold bit for bit, and six successive CX gates restored the input. [Controlled gate timings](chase-skew.csv)

## Exact outputs and replay

Across the three development circuits and the held-out circuit, all 16,777,216 complex amplitudes matched the prior Quantsim byte for byte. All 88 wire probabilities, wire orders and 12,288 seeded shots matched. The development vectors also matched the v0.4.5 hashes. Against Aer, the maximum difference across all probed amplitudes in these comparisons was 3.3e-10, and the largest wire-probability difference was 2.53e-08. The held-out circuit used the same generator, width, depth, authored gate distribution and readout addresses. [Development checks](chase-final-checks.csv) · [Held-out checks and fixture digest](chase-holdout-check.csv)

From a fresh macOS checkout with tag v0.4.5, the offline Cargo dependencies, Python 3.12 or later and Qiskit Aer 0.18.4 at `target/qedc-env/bin/python`, run the following commands. The first archive supplies shared fixtures and the full-state worker. The second includes source snapshots, the profile worker and benchmark drivers. Outputs go under `target/aer-chase/bench`. [Shared fixtures](replay.tar.gz) · [Comparison replay](chase-replay.tar.gz)

```sh
tar -xzf docs/benchmarks/grouped-norm-split/replay.tar.gz
tar -xzf docs/benchmarks/grouped-norm-split/chase-replay.tar.gz
bench=target/aer-chase/bench
python3 "$bench/prepare.py"
for method in baseline final; do
  python3 "$bench/build.py" "$method"
  python3 "$bench/verification.py" "$method"
done
python3 "$bench/final-trials.py"
python3 "$bench/final-serial.py"
python3 "$bench/aer-sweep.py"
python3 "$bench/aer-sweep.py" --confirm
python3 "$bench/holdout-fixture.py"
python3 "$bench/holdout-run.py"
python3 "$bench/holdout-check.py"
```
