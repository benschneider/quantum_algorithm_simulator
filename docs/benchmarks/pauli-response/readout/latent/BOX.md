# Handling bounds inside the Newton step

2026-12-05. The [previous fit](NEWTON.md) solved for a joint change in the couplings and clipped trial points to the allowed interval. Clipping can change the predicted effect of the whole update because the couplings interact. The new experiment solves the local quadratic model subject to the bounds, using the same compact conditional trace throughout the inner search.

## General operation

The reusable addition is `FactorPrecision::covariance_product`. Given the [innovations factorization](PRECISION.md) B H Bᵀ = D, multiplication by H applies B⁻ᵀ, D, then B⁻¹. In the original processing order the residual e equals y − bᵀh and the state updates as h′ = A h + g y. Inverting that map gives y = e + bᵀh with the same state update. Its transpose is obtained by traversing the recurrence in reverse. The two passes use O(n w²) work and O(n + w) scratch for n features and separator width w. The product includes any explicitly requested diagonal shift. It shares the existing factorization and its numerical pivot requirements. Tests compare every product column with the dense covariance across noisy separators and verify shifted systems by applying the product after a solve.

## Quadratic step

The benchmark minimizes ½ dᵀ H d − rᵀd over |k+d| ≤ 3, where r is the negative likelihood gradient at k. For a proposed set of active bounds, place the forced changes in a vector a with zero entries on the free coordinates F. Solve H_FF d_F = (r − H a)_F. The subtraction accounts for how the forced motion changes every remaining update. It uses a covariance product and a restricted solve on the same trace. A second product gives the gradient of the quadratic model. At its minimum, the free gradients vanish, the lower-bound gradients are nonnegative and the upper-bound gradients are nonpositive. If the unconstrained solution is feasible, it can be accepted immediately.

Initialize the active set with coordinates already at a bound whose negative gradient points outward or is zero. Add violated bounds and release bounds with the wrong multiplier sign in blocks, checking for repeated active sets. After a cycle or 32 block attempts, restart with feasible steps that move to the first blocking bound or release one incorrect multiplier. The feasible fallback has a budget of 8 times the number of latent features. Failure is explicit. All of this is benchmark code. The subproblem uses a 10⁻¹³ tolerance, and the outer likelihood search uses the same backtracking and 10⁻¹² stopping target as the plain projected Newton benchmark. For background on active sets see [Hintermüller, Ito and Kunisch](https://doi.org/10.1137/S1052623401383558). The experiment checks stationarity independently and makes no general convergence claim for the heuristic block updates.

## Results

[Raw measurements](box.csv) use the original 60 inverse problems, each with 238 unknown couplings on a 160-spin ladder. The benchmark compares the original plain search, its capped version and the constrained quadratic step. Each uses the same persistent release worker, known layout, zero start, bounds and statistical data. The constrained method starts its line search with the full feasible direction. Every model evaluation prepares a new trace including trial points rejected by the line search. Inner solves reuse that trace. Times include Python optimization and worker communication, excluding layout compilation, data generation and reference checks. There is one validation warmup per problem and method (repeat −1), followed by five timed repetitions with rotating method order on a single numerical thread, M1 Max. Each table entry is a median across five problems and five timed fits per problem.

| Family | Snapshots | Plain ms | Capped ms | Bound-aware ms | Model calls plain / bound-aware | Inner solves bound-aware |
|---|---:|---:|---:|---:|---:|---:|
| random | 64 | 23.18 | 23.21 | 6.76 | 56 / 14 | 19 |
| random | 256 | 4.17 | 4.18 | 4.21 | 10 / 10 | 10 |
| random | 1024 | 3.82 | 3.84 | 3.88 | 9 / 9 | 9 |
| random | 4096 | 3.87 | 3.89 | 3.92 | 9 / 9 | 9 |
| random | 32768 | 3.98 | 4.00 | 4.03 | 9 / 9 | 9 |
| random | exact | 4.09 | 4.10 | 4.14 | 9 / 9 | 9 |
| frustrated | 64 | 39.38 | 30.80 | 7.27 | 97 / 14 | 28 |
| frustrated | 256 | 24.81 | 29.59 | 7.67 | 60 / 15 | 28 |
| frustrated | 1024 | 15.79 | 19.20 | 6.74 | 37 / 14 | 20 |
| frustrated | 4096 | 6.05 | 5.63 | 6.28 | 14 / 14 | 17 |
| frustrated | 32768 | 5.76 | 5.34 | 6.06 | 13 / 13 | 16 |
| frustrated | exact | 5.94 | 5.50 | 6.23 | 13 / 13 | 16 |

Worst model calls drop from 158 with the plain search and 157 with the capped search to 18 with the constrained direction. Maximum backtracks drop from 116 and 113 to 4. The most expensive fit by inner solve count uses 52 solves. None of the 60 fits requires the feasible active-set fallback or the outer gradient fallback. The largest savings are on low-data cases with active bounds. The easier fits can already accept the unconstrained direction, and no speedup is guaranteed there.

## Validation

During the validation warmups the independent spin model checked all 726 constrained quadratic directions, with maximum projected residual 2.67e-13. Maximum final likelihood residual is 5.66e-13. Each coupling agrees with the plain fit within 2.65e-11, every sign and bound classification matches (bound tolerance 10⁻⁹), and held-out losses agree within 5.38e-13 nats per snapshot. In the stress test 15 directions required the feasible fallback, with worst projected residual 5.36 × 10⁻¹⁴ over all 256.

A separate stress test generates 256 arbitrary quadratic directions at random 22-bond candidate vectors with random target means. The targets need not describe realizable measurements. The resulting quadratic problems have well-defined constrained minima. The independent spin transfer calculation checks feasibility and projected gradient. The stress test exercises the feasible fallback. This is a numerical optimization check and gives no information about the statistical accuracy of individual fitted couplings. The workloads are narrow ladders, and difficult active sets can require many restricted solves. Automatic dispatch and sampling are unchanged.

Use the [worker build](../reference/README.md#reproduce) and the inverse experiment environment.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$QPY" "$p/latent_box.py" "$d/worker" 5
```
