# When do calibration shots pay for themselves?

5 December 2026 · experimental Quantsim core on a451a74 · simulation on macOS arm64

The [four-setting calibration](BATCHES.md) reduces systematic error. At a fixed total shot budget, it also leaves fewer shots for each unknown vector and adds uncertainty from fitting the response. We measured all three effects. For stable modeled faults, the first beneficial reuse count on the tested grid was 64 vectors at 4,096 shots per vector, four at 16,384 shots, and one at 65,536 shots. These are choices from a finite allocation grid for this distribution. The smallest gain is marginal.

| Budget per vector | Vectors sharing calibration | Shots in each of four probes | Shots per unknown vector | Baseline RMS (rad) | Calibrated RMS (rad) |
|---:|---:|---:|---:|---:|---:|
| 4,096 | 64 | 1,024 | 4,032 | 0.016614 | 0.016576 |
| 16,384 | 4 | 1,024 | 15,360 | 0.008845 | 0.008693 |
| 16,384 | 16 | 4,096 | 15,360 | 0.008845 | 0.008490 |
| 65,536 | 1 | 1,024 | 61,440 | 0.005365 | 0.004731 |
| 65,536 | 16 | 4,096 | 64,512 | 0.005365 | 0.004256 |

At 65,536 shots and 16 vectors, stable calibration reduces RMS by 20.7% (paired device bootstrap interval 19.1%–22.1%). Adding 0.05 rad of drift per gate reduces the gain to 17.7%. Replacing the faults with independent errors of the original magnitude raises RMS from 0.005401 to 0.006564 rad, a 21.5% deterioration. A reuse policy needs evidence of stability. The [full grid](budget.csv) includes cases where the training policy chooses no calibration. The intervals are pointwise over held-out device profiles with the training policy fixed.

## Experiment

The 18-qubit ladder has 16 signed target offsets of magnitude 0.03–0.09 rad and eight faulty reference gates with per-gate angle-vector norm 0.1 rad. Each physical readout bit flips independently with probability 1%. The baseline already corrects the resulting two-bit attenuation by dividing by (1−2p)², assuming the rate is known for free. The calibrated estimator fits eight two-by-two matrices from four positive π/2 settings at known zero background, including readout attenuation in the fitted response. It uses their inverses on the observed scores. For determinant below 0.25 the benchmark falls back to the known attenuation for that pair. No fallback occurred on the sampled grid. Probe amplitudes and the zero reference are assumed accurate. There is no extra charge for time spent switching settings.

For R vectors, B shots per vector and k shots per calibration setting, the total is exactly R B. Calibration takes 4k and each vector gets N = B − 4k/R. Candidate k values are 0, 64, 256, 1,024 and 4,096, excluding nonpositive N. R runs through powers of two from 1 to 128. We choose k on 64 simulated training devices under stable faults, then report performance on 64 held-out devices under stable, shifted and independently replaced faults. Drift describes a change between calibration and use, held fixed during use. It has no time dependence within the reuse window. Each profile has eight sampled target vectors. The risk is the expected squared error per component of a randomly drawn vector. Reuse changes the amortized shot cost. The experiment does not simulate a time series of 128 vectors or claim independent errors across vectors sharing a calibration.

## Compute the risk from a few observables

For a measured pair Y of signed parities, the two means and the mean of their product determine all four joint probabilities. The product mask is the XOR of the two physical masks, so the noise model accounts for shared bits. Quantsim evaluates these 24 joint moments across the eight pairs using reusable Pauli response plans. No independent-bit approximation is needed. Full Qulacs states checked all 24 moments at 48 points with maximum error 1.02 × 10⁻¹⁴. Four calibration points and 24 measurement points per device give 3,584 parameter vectors in the sweep.

Given a fitted inverse A, the expected squared Euclidean error on one pair is ‖A μ − θ‖² + tr(A Σ Aᵀ)/N, with μ and Σ the mean and covariance of one noisy shot. This integrates measurement shot noise exactly. We average over 256 multinomial calibration draws per pair and profile to account for uncertainty in A. The total component MSE is a sum of pair losses, so correlations between pairs do not enter this metric. The calculation preserves within-pair correlations and uses the actual four-setting shot cost. It is insufficient for the probability of getting all 16 signs correct. The [risk coefficients](budget_coeff.csv) allow other allocations of the measurement shots to be checked without rerunning the circuit. Related work on [readout mitigation](https://doi.org/10.1103/PhysRevA.105.032620) discusses sampling overhead.

An [independent sampling check](budget_check.csv) uses eight fresh profiles, 64 independent repetitions each, 1,024 shots per probe and 15,360 measurement shots. It samples full physical bit strings from the Qulacs probability distribution convolved with the 18 independent flips. The expected RMS from Quantsim is 0.008694 rad, and the observed RMS is 0.008696 rad. Every profile's MSE discrepancy is within 1.08 empirical standard errors of its shot experiment.

## Engine change

ResponsePlan::expectation uses the same forward arithmetic as evaluate and skips reverse differentiation and gradient buffers. The gradient API remains available. [Matched timings](budget_timing.csv) use 11 pairs of fresh processes with alternating order. Each process builds 24 plans and evaluates 1,024 identical parameter vectors with 40 slots. Median evaluation time fell from 139.85 to 55.40 ms (2.52×). Median setup took 66.18 and 66.31 ms respectively. Timings exclude parameter parsing, output formatting and process startup. All 24,576 outputs agreed bit for bit, and the full risk coefficient CSV was unchanged. The improvement is measured on repeated expectation queries. Time to build the plans dominates a single query.

## Reproduce

Use the worker and design JSON from the [reference setup](README.md#reproduce). QPY needs NumPy 2.4.6 and Qulacs 0.6.14.

```sh
"$QPY" "$p/budget.py" "$d/worker" "$d/design.json" > "$d/coeff.csv"
"$QPY" "$p/budget.py" summary "$d/coeff.csv"
"$QPY" "$p/budget_check.py" "$d/worker" "$d/design.json"
"$QPY" "$p/budget_timing.py" "$d/worker" "$d/design.json"
```

The [two-period drift check](DRIFT.md) compares adaptive refresh with a tuned fixed refresh under the same total shot budget.
