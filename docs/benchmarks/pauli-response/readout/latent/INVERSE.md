# Learning interactions from equilibrium snapshots

2026-12-05. In the [forward experiment](ISING.md) we specified how neighboring spins interact. Here we hide the strengths and signs of all 238 interactions on a 160-spin ladder. Each observation is a full equilibrium snapshot. The fitting routine receives the known layout and the measured frequency of agreement on each bond. Those frequencies suffice for the likelihood in this model. This is a benchmark of the [inverse Ising problem](https://arxiv.org/abs/1702.01522) using the general Quantsim conditional readout engine.

## Blind fit

An independent classical transfer matrix generates training snapshots and 8,192 held-out snapshots per instance. Five instances have independent signs and magnitudes uniform on [0.4, 1.2]. Five have a conflict on every square, magnitudes uniform on [1.4, 2.2] and randomized signs obtained by relabeling individual spins. Coupling generation, training and held-out sampling use separate seeded streams. Training sizes are nested prefixes. Every fit starts at zero, including the separate control given the exact population means. The fitter receives neither the model label, the true couplings, the held-out observations nor the population means for finite-data runs.

A persistent Rust worker compiles the circuit layout once. At each candidate it updates the rotation angles and rebuilds the conditional trace. Its log event probability gives log Z and one backward pass gives every model bond mean. SciPy minimizes log Z minus the dot product of the couplings and observed means. Its gradient is the model means minus the observed means. All couplings are bounded to [−3, 3] to keep estimates finite when observations omit rare configurations. L-BFGS-B can stop on small objective changes before the gradient settles. We restart from its current estimate up to nine times when the projected gradient exceeds 3 × 10⁻⁷ and require a final maximum residual below 3 × 10⁻⁶. A naive baseline estimates each coupling from its own observed mean via inverse tanh with the same bounds. Interactions around loops can make this baseline infer the wrong sign even with unlimited observations.

## Recovery and prediction

[Raw results](inverse.csv) cover 50 blind fits and ten population controls. Wrong signs are totals over five instances per family, each with 238 bonds. A zero estimate counts as wrong. Coupling errors are pooled root mean square errors in dimensionless units. KL is the mean excess log loss in nats per complete configuration, evaluated over the true distribution with the independent transfer matrix. It is zero for a perfect prediction. The CSV also includes empirical excess log loss on held-out observations, the uniform and naive baselines and the number of estimates on a bound.

| Family | Snapshots | Wrong signs / 1,190 | Naive wrong | Coupling RMSE | KL (nats) |
|---|---:|---:|---:|---:|---:|
| random | 64 | 9 | 37 | 0.649 | 3.1 |
| random | 256 | 0 | 38 | 0.199 | 0.525 |
| random | 1024 | 0 | 34 | 0.0635 | 0.119 |
| random | 4096 | 0 | 35 | 0.0304 | 0.0281 |
| random | 32768 | 0 | 36 | 0.0104 | 0.00337 |
| random | exact | 0 | 36 | 1.34e-07 | 1.02e-13 |
| frustrated | 64 | 0 | 142 | 0.71 | 2.01 |
| frustrated | 256 | 0 | 135 | 0.6 | 0.591 |
| frustrated | 1024 | 0 | 135 | 0.273 | 0.135 |
| frustrated | 4096 | 0 | 137 | 0.0899 | 0.0289 |
| frustrated | 32768 | 0 | 135 | 0.0305 | 0.00374 |
| frustrated | exact | 0 | 137 | 1.67e-06 | 2.12e-12 |

At 256 snapshots per instance the joint fit recovers every sign across both families. Even with exact population means the local baseline misclassifies 173 signs. The strength errors at 256 snapshots remain substantial. At 32,768 snapshots the frustrated family has roughly three times the strength error of the random family, yet their predictive losses are close. This distinction is consistent with some directions in coupling space barely changing the distribution.

## Can a fit estimate its own uncertainty?

Differentiating a model bond mean with respect to another coupling gives the covariance of those two bond products. The resulting matrix F is also the Fisher information per complete snapshot. With M independent observations the measured means have covariance F/M. Linearizing the moment equations gives an approximate coupling covariance F⁻¹/M. Thus the predicted squared error per coupling is trace(F⁻¹)/(238 M). Small eigenvalues identify combinations of strengths that the data constrain weakly. A second-order expansion gives expected KL approximately 238/(2 M) when the model is identifiable and the fit is interior. Both predictions are local large-sample approximations.

We calculate F at the fitted couplings for M = 32,768 using central differences of the Quantsim means with step 10⁻⁴. This diagnostic has no access to the true couplings. It costs 476 additional worker evaluations and a dense symmetric eigendecomposition. In the table, predicted errors are pooled in quadrature. Times are medians over five distinct instances on an M1 Max with one numerical thread. Fit wall time includes Python optimization and worker communication, excluding layout compilation, observation generation, scoring and the separate uncertainty diagnostic.

| Family | Predicted RMSE | Measured RMSE | Expected KL | Measured KL | Held-out excess | Fit (ms) | Sensitivity (ms) |
|---|---:|---:|---:|---:|---:|---:|---:|
| random | 0.0107 | 0.0104 | 0.00363 | 0.00337 | 0.00342 | 22.2 | 160.8 |
| frustrated | 0.0310 | 0.0305 | 0.00363 | 0.00374 | 0.00422 | 102.9 | 162.7 |

## Checks and scope

For a ten-spin ladder we enumerate all 1,024 configurations, verify the transfer sampler's complete law, compare each Quantsim mean with a finite difference of the enumerated log Z, and compare the sensitivity matrix with the enumerated covariance. At every final 160-spin fit we independently recompute log Z and every bond mean. The control fits test inversion with sampling noise removed. The two families differ in both sign structure and strength, so their difference cannot be attributed to frustration alone.

Maximum absolute discrepancy from the transfer matrix across all 60 fitted vectors was 2.27e-13 for log Z and 3.77e-14 for any bond mean. Maximum projected gradient was 2.82e-07. A second run reproduced all fit and prediction metrics apart from timing. The forward sampling validation CSV was byte-identical after adding the persistent worker mode.

This tests a correctly specified classical model, noiseless full spin measurements, independent snapshots, known graph and zero external field. Only dimensionless couplings are identifiable without a temperature calibration. The number of samples needed for accurate recovery varies by model and parameter. The small number of instances gives no universal threshold. The engine remains unchanged and the optimizer is benchmark code. A useful next test is computing covariance times a vector directly on the conditional trace to avoid repeated parameter perturbations when estimating sensitivity.

Use the [worker build](../reference/README.md#reproduce) and the Qulacs Python environment with SciPy 1.17.1.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$QPY" "$p/latent_inverse.py" "$d/worker"
```

The [direct covariance experiment](COVARIANCE.md) computes the full sensitivity matrix from one conditional trace.
