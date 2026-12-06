# Fitting with compact curvature

2026-12-05. The [implicit precision experiment](PRECISION.md) computed individual errors after fitting. Here we use the same solve during fitting. The likelihood gradient tells us which measured bond means the model still misses. The curvature tells us how a change to one coupling affects all the means. Solving for a joint change can correct many discrepancies together.

## Method and bounds

For the [inverse Ising likelihood](INVERSE.md), the gradient is the model mean vector minus the observed mean vector. The Hessian is the conditional covariance of the bond products. A Newton step solves H d = −g. The worker constructs one conditional trace per trial point and computes both the means and the curvature from it. A coupling at a bound with its negative gradient pointing outward or zero is fixed for the current direction. The remaining principal subsystem gives the direction on the free coordinates. The active set is recomputed at each trial point.

The new general `factor_shifted_precision` API factors a conditional covariance plus an explicit nonnegative diagonal. This follows from the [innovation derivation](PRECISION.md) by adding independent variance to a feature, which changes only its input variance. To solve a principal subsystem, replace excluded features by zero and add a unit diagonal only to those rows. Their cross covariances vanish. The remaining block is precisely the desired Hessian, and excluded components with zero right-hand side stay fixed. This operation leaves the likelihood and probability model unchanged. The unshifted API keeps its original behavior. Tests compare shifted and restricted solves and diagonals with dense systems, including noise and invalid shifts.

The benchmark uses projected Newton with backtracking, related to [Bertsekas (1982)](https://web.mit.edu/people/dimitrib/ProjectedNewton.pdf). The bounds are [−3, 3] for all methods. The capped version scales the whole direction so its largest proposed change is at most one dimensionless coupling unit. The plain version starts with the full direction. Each trial clips to the box and checks the directional slope and Armijo decrease. Near roundoff the search can accept a step that reduces the projected residual within an explicit objective tolerance. It halves the step after rejection and can fall back to the negative gradient. The projection residual is the maximum absolute difference between the candidate and the projection of candidate minus gradient. Its target is 10⁻¹². Every trial evaluation includes curvature even if subsequently rejected. The benchmark is an experiment on these models, without a general convergence guarantee. A failed curvature pivot would terminate the worker.

## Matched fits

[Raw results](newton.csv) use the same ten 160-spin instances, nested data prefixes, independent held-out snapshots and exact population controls as the original inverse study. All fits start at zero. Each method runs three times per problem with rotating order, on an M1 Max with one numerical thread. Wall times cover the complete optimization including worker communication. Data generation, shared circuit layout compilation and scoring are excluded. The native time column in the CSV covers the worker calculation only. L-BFGS-B uses the original optimizer and restart thresholds with a binary means protocol. Its gradient tolerance is looser than the Newton target. The dense Newton variant uses the same capped search and free-set policy, returning the full covariance to Python for a SciPy positive-definite solve. The compact version returns a direction from Rust. Thus the dense comparison includes the difference in communication costs. The optimizer is benchmark code, with no automatic solver changes.

| Family | Snapshots | L-BFGS-B ms | Dense capped ms | Compact plain ms | Compact capped ms | Calls L-BFGS-B / capped |
|---|---:|---:|---:|---:|---:|---:|
| random | 64 | 83.01 | 89.79 | 23.04 | 23.05 | 250 / 56 |
| random | 256 | 27.85 | 14.72 | 4.16 | 4.15 | 79 / 10 |
| random | 1024 | 21.84 | 13.10 | 3.81 | 3.81 | 65 / 9 |
| random | 4096 | 20.25 | 13.04 | 3.86 | 3.86 | 60 / 9 |
| random | 32768 | 19.39 | 13.13 | 3.98 | 3.97 | 56 / 9 |
| random | exact | 20.19 | 13.05 | 4.06 | 4.06 | 60 / 9 |
| frustrated | 64 | 145.06 | 114.41 | 39.10 | 30.46 | 457 / 76 |
| frustrated | 256 | 173.40 | 111.43 | 24.66 | 29.14 | 535 / 71 |
| frustrated | 1024 | 129.38 | 70.95 | 15.64 | 19.00 | 394 / 45 |
| frustrated | 4096 | 123.84 | 18.94 | 6.01 | 5.57 | 377 / 13 |
| frustrated | 32768 | 89.23 | 17.47 | 5.75 | 5.29 | 271 / 12 |
| frustrated | exact | 87.84 | 17.49 | 5.93 | 5.45 | 267 / 12 |

Each cell is a median over 15 fits. The cap reduces calls on 25 of 60 problems, increases them on 6 and ties on 29. Worst evaluations change from 158 to 157. The capped search still needs up to 113 backtracks, with up to 48 fitted couplings at bounds. The cap has no universal advantage. No capped fit needed the gradient fallback.

## Checks

Maximum individual coupling discrepancy from dense capped Newton is 5.59e-13, and the maximum absolute held-out loss difference is 2.49e-13 nats per snapshot. The independent spin transfer calculation gives a maximum projected residual of 8.98e-13. In the exact population controls the largest coupling error against truth is 2.93e-12. Each fit reproduces the sign-error count from the original inverse experiment, with held-out losses within 1.69e-06 nats of that experiment. The dense and compact capped fits agree on the number of bound estimates. The 50 finite-data fits keep their sampling error.

The cap is a trial step scale in this dimensionless model. It is not a general parameter threshold for quantum circuits. An exploratory shift on every free coordinate proportional to the projected residual left some very long searches and was not used in the reported comparison. The API supports explicit shifts for other uses. All model data are synthetic, and the curvature identity depends on the exponential-family parameterization. More accurate numerical minimization does not remove statistical uncertainty.

Use the [worker build](../reference/README.md#reproduce) and the inverse experiment environment.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$QPY" "$p/latent_newton.py" "$d/worker" 3
```

The [bound-aware experiment](BOX.md) solves the constrained quadratic model inside each step.
