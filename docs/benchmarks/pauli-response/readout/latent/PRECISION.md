# Individual uncertainties from small separators

2026-12-05. The [covariance experiment](COVARIANCE.md) built a dense matrix of how fitted bonds respond to one another. The uncertainty of each coupling only needs the corresponding diagonal entry of the inverse. Quantsim now factors that inverse directly from the conditioned trace. The same factors solve linear systems for arbitrary right-hand sides.

## What makes the matrix compressible?

Split the chain of latent choices at any boundary. Once the boundary state is specified, the two sides are independent under the conditioned law. For feature vectors U and V on the two sides and boundary state S, their cross covariance equals the covariance of E[U|S] and E[V|S]. If S has w possible values, centered functions of S lie in a space of dimension at most w−1. The entire block coupling the two sides therefore has rank at most w−1. On the ladder w is two, even though there are 238 different bonds. The full covariance can still have rank 238. Its off-diagonal blocks across cuts have the small rank. This is related to [structured covariance factorizations in time series](https://arxiv.org/abs/1703.09710). Here the generators are obtained from a conditional parity trace.

## Factorization

Process features in the backward sampling order, integrating noise layers first. Let x and x′ be centered vectors of current and next state indicators, dropping the last indicator because they sum to one before centering. Let y be the centered local feature. The edge probabilities give the linear conditional expectations E[x′|state] = T x and E[y|state] = bᵀx. They also give the unconditional variance v of y and cross moment c = E[x′y] under the event. Centered categorical indicators span every centered function of the state, so these formulas require no Gaussian assumption.

Let h be the best linear prediction of x from the previously processed features and S its covariance. Initially both are zero. By conditional independence, the best linear prediction of y is bᵀh and that of x′ is T h. The residual e = y − bᵀh is orthogonal to all previous features. Its variance is d = v − bᵀS b and its covariance with x′ is c − T S b. Set g = (c − T S b)/d. Orthogonal projection then updates h′ = T h + g e and S′ = T S Tᵀ + d g gᵀ. Store b, g, A = T − g bᵀ and 1/d for each step. This is unpivoted elimination using small state matrices. The residuals are uncorrelated and need not be statistically independent.

The linear map B from a feature vector to its residuals is triangular with unit diagonal in processing order. Since B C Bᵀ = D for covariance C and diagonal residual variances D, the precision is Bᵀ D⁻¹ B. Applying the map, scaling and applying its transpose solves C x = rhs. To obtain every diagonal entry, traverse the coefficients in the opposite order. Let P be the quadratic cost of the remaining residuals induced by a state perturbation with all remaining inputs zero. Initially P = 0. A unit input at this step has cost 1/d + gᵀ P g, which is its precision diagonal entry. Then update P to Aᵀ P A + b bᵀ/d. This gives all entries without separate solves.

`ConditionalParitySampler::factor_precision` accepts the same bounded per-bin features as `factor_covariance`, a maximum separator width and a positive minimum residual variance. The returned `FactorPrecision` owns its coefficients and supports `diagonal` and `solve`. With n features and width w, factoring and extracting the diagonal cost O(n w³) plus reading source bins and trace edges. Storage for coefficients and solve work are O(n w²). This is linear in n for bounded w. Layout analysis and trace construction have their own costs. Small pivots return an error, with no implicit regularization. A successful pivot test is not a condition number certificate. Broad separators can make this method expensive. Automatic dispatch and seeded sampling are unchanged.

## Matched uncertainty benchmark

[Raw measurements](precision.csv) use 50 fitted instances across five widths, each with 32,768 training snapshots. At each width there are five random and five fully frustrated ladders generated as in the [inverse experiment](INVERSE.md). Each diagnostic reuses the layout and builds one trace from the fitted angles. Dense Cholesky uses the Quantsim covariance and SciPy LAPACK triangular inversion to get all inverse diagonal entries. The earlier eigenvalue diagnostic gives the pooled uncertainty only. The new method factors the covariance of all latent features, including the independent root, and returns the bond diagonal. Each standard error estimate is the square root of the corresponding diagonal divided by the observation count, with the division inside the square root. These are local asymptotic estimates.

Times are median milliseconds over seven calls per fitted instance after one warmup, 70 measurements per method per width, rotating method order. Apple M1 Max, single numerical thread, persistent release worker. Wall times include transmission of parameters and results and the uncertainty calculation. They exclude layout compilation, fitting and independent checks. The implicit method transmits a vector, the dense methods transmit the matrix. Native time includes angle conversion, trace construction, factorization, diagonal extraction and ordering. The coefficient count includes the independent root. Counts exclude allocation headers, spare capacity, trace and workspace. They are not peak RSS measurements.

| Spins | Bonds | Dense entries | Coefficients | Eigen wall | Cholesky wall | Implicit wall | Implicit native |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 13 | 169 | 49 | 0.041 | 0.042 | 0.033 | 0.012 |
| 20 | 28 | 784 | 109 | 0.076 | 0.067 | 0.053 | 0.024 |
| 40 | 58 | 3364 | 229 | 0.211 | 0.139 | 0.093 | 0.048 |
| 80 | 118 | 13924 | 469 | 0.708 | 0.349 | 0.176 | 0.100 |
| 160 | 238 | 56644 | 949 | 2.791 | 1.040 | 0.362 | 0.223 |

At 160 spins the implicit diagnostic is 2.87 times faster than the matched Cholesky diagnostic for individual errors and 7.71 times faster than the eigenvalue diagnostic for pooled error. Across the 50 instances the largest relative diagonal error is 5.97e-13 and the largest absolute standard error discrepancy is 1.84e-14. The maximum absolute solve residual is 1.10e-12 and the maximum relative Euclidean solution error is 1.77e-12. The largest reference spectral condition number is 2705.

The independent spin transfer calculation constructs the full covariance at each fitted vector. NumPy inversion gives each reference diagonal and a reference solve for a fixed signed probe vector. The reference covariance was previously checked by enumeration. Native and WebAssembly tests also solve every coordinate vector against the direct covariance with multi-bin features, overlapping checks and readout noise, reaching width 16. They test singularity from two perfectly correlated fluctuating features, constant features, budgets, invalid inputs and seeded stream preservation. These experiments check numerical agreement, not statistical coverage of confidence intervals. The precision matrix is Fisher information inverse for the specified exponential family. This interpretation requires a separate derivation for other parameterizations.

Use the [worker build](../reference/README.md#reproduce) and the inverse experiment environment.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$QPY" "$p/latent_precision.py" "$d/worker"
```

The [bounded Newton experiment](NEWTON.md) uses the compact solve during fitting and compares it with dense curvature and L-BFGS-B.
