# How sensitive are the fitted interactions?

2026-12-05. The [blind recovery test](INVERSE.md) predicted typical coupling error using the sensitivity of each fitted bond mean to changes in every coupling. Central differences evaluated 476 nearby models to obtain the 238 × 238 matrix. Here we use one conditional trace at the fitted parameters to compute the full matrix.

## Why one trace suffices

Consider multiplying each configuration's weight by exp(t f), where f is a feature of that configuration. Differentiating a normalized mean of g at t = 0 gives E[gf] − E[g]E[f]. The second term comes from differentiating the normalization. This identity also holds with a fixed conditioning event. For the inverse Ising experiment the couplings appear linearly in the exponent and each bond product is a feature. Their conditional covariance therefore gives the derivative matrix of bond means and the Fisher information of a full spin snapshot. The identity does not turn arbitrary circuit angle derivatives into bond covariances. For related work on computing moments through dynamic programming see [Li and Eisner (2009)](https://aclanthology.org/D09-1005/).

The new opt-in `ConditionalParitySampler::factor_covariance` takes one scalar feature per ideal latent factor, specified as a value in [−1, 1] for each bin. It integrates modeled noise. A backward pass first obtains the feature means. For each later factor, weight the probability reaching each predecessor state by that factor's centered feature. Propagate these signed masses backward using the stored conditional transition probabilities. Multiplication by each earlier centered feature and summation gives its covariance with the later one. Two partial paths reaching the same state admit exactly the same continuations. A separator with one possible state makes the earlier and later choices independent, so we can stop propagation there. The implementation shares the trace across features and uses four working vectors sized to its maximum layer width. It leaves the random stream unchanged.

This approach uses multiple backward passes through one trace. For n features and E retained edges the work is O(n² + (n+1)E + number of bins). Storage beyond the existing trace is the dense output, centered bins and working vectors. The caller sets a limit on output entries. Features may be rescaled before calling. The underlying conditional probabilities still have binary64 precision. The matrix describes the latent features under the specified condition. Which entries describe observable physical quantities depends on the encoding.

## Matched measurement

The [raw results](covariance.csv) use the ten 160-spin ladders fitted to 32,768 snapshots each. The benchmark regenerates the same training data, refits each model, then compares three diagnostics at the same fitted vector. Each uses a persistent worker and the same circuit plan. The original Python loop sends 476 requests for means. The native finite difference loop uses the same step of 10⁻⁴ and symmetrization in one request. The direct method uses one native request and one trace, including the root factor before selecting all bond entries. Both native methods return the same dense 238 × 238 binary64 payload. All diagnostics use the same NumPy eigensolver to predict the root mean square coupling error. No fitting time or observation generation is included.

The table reports medians of 50 timed calls per method, five repetitions on each of ten instances with one untimed warmup per method per instance. Method order rotates each round. Apple M1 Max, one numerical thread, release worker, separate from compilation. Native time includes preparation of angles, conditional traces and matrix assembly. Matrix wall time includes worker communication. Total adds the eigensolver and uncertainty calculation. Errors are maxima across all entries and instances.

| Method | Traces | Native (ms) | Matrix wall (ms) | Total (ms) | Max entry error |
|---|---:|---:|---:|---:|---:|
| Python finite differences | 476 | — | 160.930 | 162.849 | 3.47e-09 |
| Native finite differences | 476 | 71.503 | 71.860 | 73.873 | 3.47e-09 |
| Direct covariance | 1 | 0.706 | 1.055 | 3.040 | 1.93e-14 |

The full diagnostic is 53.6 times faster than the original Python loop and 24.3 times faster than the matched native finite differences (ratios of medians). The predicted coupling error differs from the independent reference by at most 2.84e-15 in absolute units. The eigensolver now accounts for most of the diagnostic time. The benchmark covers narrow ladders and makes no performance claim for wide traces.

## Independent checks

The reference propagates spin probabilities on four states per column. It also propagates each previous bond's first moment by current spin state, recording pair products as new bonds are introduced. It uses the spin transition kernels from the independent observation generator. On ten spins both calculations are checked against the full Gibbs distribution by enumeration. The native and WebAssembly tests also exhaustively sum a multi-bin latent circuit with overlapping parity rows and shared readout flips at five rates and four masks. They check symmetry, independence when unconstrained, invalid features, output budgets and unchanged seeded draws. All 60 original inverse fits and controls reproduce their previous numerical metrics. Automatic solver selection is unchanged.

Use the [worker build](../reference/README.md#reproduce) and the same environment as the inverse experiment.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$QPY" "$p/latent_covariance.py" "$d/worker"
```

The [implicit precision experiment](PRECISION.md) obtains individual uncertainty estimates directly from small separators.
