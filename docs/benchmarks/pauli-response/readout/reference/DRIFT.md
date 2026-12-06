# Is a drift check worth its shots?

5 December 2026 · experimental Quantsim core on a451a74 · two simulated measurement periods

The [reuse experiment](BUDGET.md) showed that stale calibration can hurt. We compared checking for change against a fixed schedule that already budgets for fresh calibration. Each method gets the same number of shots in each period and estimates four hidden vectors per period. The check uses a small initial sample from each of the four calibration settings. If it detects a change, it collects more shots in those same settings and discards the previous period's matrix. Otherwise it pools the old and new data. The check shots are retained in either case.

## Design and verification

The 18-qubit ladder has 16 target offsets with independent signs and uniform magnitudes 0.03–0.09 rad. The eight faulty H gates each have a random X/Y/Z error vector of norm 0.1 rad. Every measured bit flips independently with probability 1%. In the second period, the faults are unchanged, replaced on both gates of one randomly chosen reference wire, or replaced on all eight gates. The last two scenarios preserve the error magnitude distribution. The faults are constant within each period. Calibration probes start at known zero target angles, and the probe amplitudes are assumed accurate.

The comparison uses 128 simulated profiles with 128 calibration draws per profile and scenario. Training uses the first 64 profiles on a 50/50 mixture of stable and complete replacement. The other 64 are held out. Partial changes are excluded from training. The study followed a preliminary sweep on a separate seed. The reported sweep introduces fresh profiles, intermediate shot allocations, regularization for both policy families and a diagnostic for concentrated changes. It evaluates complete policies chosen on the training split. A paired bootstrap resamples held-out profiles 2,000 times for pointwise ratio intervals with the learned policies fixed. The [data](drift_policy.csv) include RMS over both periods and the second period alone, trigger rates and mean calibration costs.

A budget B per vector gives 4B shots per period. An initial calibration uses 1,024 or 4,096 shots in each of four settings, depending on B. All calibrated methods share this initial fit. A second-period allocation of k per setting leaves B−k shots for each of four vectors. This is enforced for every realization of the decision. The no-calibration control spends every shot on target vectors and corrects for the known readout attenuation. Fixed alternatives reuse, abandon, refresh, pool by shot count, or mix the old and new matrices in a fixed ratio. Fresh allocations range from 64 to 4,096 shots per setting. Both adaptive and fixed fits may shrink the matrix toward the known readout attenuation times identity using a weight equivalent to 0, 256 or 512 shots. These weights cost no physical shots. The benchmark does not optimize the first-period allocation jointly with the second.

The pilot measures changes in the 16 off-diagonal response coefficients. We test squared distance, the sum of the two largest squared block distances, and projection along the old coefficients. The distance statistics divide by the approximate per-entry variance 1/p + 1/k₀, where p and k₀ are pilot and previous shots per setting. Thresholds are trained for estimation loss and have no universal false-alarm interpretation. A trigger means the policy spends more shots, and the pilot is included in that allocation. Changed faults may have little effect on the response, so detection rate alone gives an incomplete picture of the estimator. Related [hardware work on tracking drift](https://www.nature.com/articles/s41467-020-19074-4) studies time series. This experiment covers a single transition between stationary periods.

The global decision uses all eight pairs, so correlations between their calibration estimates matter. We verified from the active gate graph that the four measured pairs in each probe setting belong to disjoint components starting from product input. The two scores within each pair retain their joint distribution, including readout flips on shared bits. The pairs in a setting are independent under this fault model. For four profiles or scenarios and all four settings, we checked the resulting joint probabilities of all 256 score patterns against full Qulacs states convolved with the physical readout errors. The residual is reported below. The unknown-vector measurements can have dependencies across blocks. Their expected squared error is a sum over blocks, allowing measurement shot noise to be integrated exactly conditional on the fitted matrices and the actual measurement budget. The same pilot sample determines the decision and enters the fit, preserving selection effects.

## Results

At 65,536 shots per vector, the selected fixed method refreshes each setting with 4,096 shots. The adaptive method starts with 1,024 per setting and refreshes to 4,096 if normalized squared distance exceeds 28. Both use regularization weight 256 in the second period. The table reports RMS over both periods with the same total of 524,288 shots for eight vectors. Calibration shots saved in the second period are reassigned to the four unknown vectors in that period.

| Second-period faults | Refresh rate | Mean second calibration shots | Fixed RMS (rad) | Adaptive RMS (rad) |
|---|---:|---:|---:|---:|
| Stable | 3.1% | 4,474 | 0.004348 | 0.004289 |
| One wire changed | 66.9% | 12,321 | 0.004348 | 0.004365 |
| All replaced | 99.3% | 16,299 | 0.004348 | 0.004350 |
| Half stable, half replaced | 51.2% | 10,386 | 0.004348 | 0.004320 |

The fixed refresh spends 16,384 calibration shots in the second period. On the mixture the check redirects 36.6% of those shots and improves total RMS by 0.64% (paired interval 0.62%–0.66%). Blind reuse after full replacement gives 0.006868 rad RMS in the second period, while checking gives 0.004347 rad. The fixed refresh gives 0.004343 rad in that period. For a partial change the peak detector triggers in 72.6% of runs and yields 0.004358 rad over both periods, still slightly worse than the fixed refresh. Replacing both faults on one wire does not necessarily change its observable response appreciably. The result supports guarding against blind reuse, with little advantage over a well-chosen fixed refresh. The adaptive method also requires a decision between rounds and may need to repeat the probe settings. Switching time is outside the budget.

At 16,384 shots per vector, the selected fixed policy collects 512 shots per setting and blends the old and new estimates with regularization. The adaptive policy starts at 256 per setting and refreshes to 512. It triggers for 8.6% of stable, 33.8% of partial and 82.2% of fully replaced profiles and draws. Mixture RMS is 0.008635 rad for the fixed policy and 0.008613 rad with the check, a 0.26% improvement. It again loses on the partial-change case. The detector remains a benchmark experiment. There is no change to automatic dispatch or default calibration behavior.

The maximum discrepancy of the 4,096 joint probabilities checked against Qulacs was 2.59 × 10⁻¹⁵. An independent arithmetic check compared the per-draw loss with the earlier calibration risk formula on 32 synthetic matrix ensembles, agreeing within 3.47 × 10⁻¹⁸. The joint factorization is useful beyond this policy comparison. Disjoint active circuit components enable exact sampling of all required signals in a probe from small joint distributions. This follows from the product input and independent errors, and requires a separate check from the marginal batching certificate.

## Reproduce

Use the worker and design JSON from the [reference setup](README.md#reproduce). Run with NumPy 2.4.6 and Qulacs 0.6.14. The workload checks the active components and the noisy joint distribution before evaluating policies.

```sh
"$QPY" "$p/drift_policy.py" "$d/worker" "$d/design.json"
```
