# Taguchi screening for Quantsim

2026-12-05. The [run matrix](matrix.csv) lists every run in execution order with decoded settings, external conditions, seed, replicate and phase. The two workflows share the design and analysis code. Each has its own response and units. This first study covers the recent optimizer and angle calibration experiments. It leaves the production selector unchanged.

## Factors and arrays

| Workflow | Control A | Control B | Control C | External condition 1 | External condition 2 | Response |
|---|---|---|---|---|---|---|
| [160-spin fit](../BOX.md) | Dense or compact curvature | Projected or bound-aware direction | Step cap off or on | Random or stronger frustrated ladder | 64 or 32,768 snapshots | Full fit wall time in ms, subject to numerical checks |
| [15-angle calibration](../CONTRAST.md) | Probe 0.15, 0.30 or 0.45 rad | 8,192, 32,768 or 131,072 total shots | AABB, ABAB or ABBA | Mean pair flip rate 4% or 12% | Rate change 0 or +6 percentage points | Angle RMSE in radians, failure count reported separately |

A and B in the schedule names denote positive and negative reference settings. Each of four time blocks uses a quarter of the total shots. The pair rate varies linearly from mean minus half the change to mean plus half the change. Independent flips at 2% and a global flip at 4% are constant. The estimator receives no noise rates. ABBA gives both settings the same average time. Since the channel depends affinely on this one varying rate, the average channel is identical across settings under ABBA. This explains exact population cancellation for this model. Different drift profiles or setting-dependent noise require new tests.

The inner designs use the following level codes, starting at zero. Each pair of columns contains every level pair once. Each inner row is crossed with all four external condition pairs (two columns of L4). The optimizer screen uses 4 of 8 possible control combinations, and calibration uses 9 of 27. The complete confirmation grid is intentional here because it is small enough to measure the cost of choosing a suboptimal row. A larger study can confirm a shortlist and selected interaction probes.

| Array | Inner rows ABC |
|---|---|
| L4 | 000, 011, 101, 110 |
| L9 | 000, 011, 022, 101, 112, 120, 202, 210, 221 |

Screening uses seeds 101–104. Confirmation uses 301–304. Runs are randomized within workflow, seed and replicate. Each seed supplies matched instances across control settings. The four outer conditions are weighted equally. Each fit runs twice, and each calibration row aggregates 64 independent simulated experiments. The fresh seeds are the independent instance replicates. Timing repeats and multinomial draws within an instance do not add independent circuit instances. There are 272 screening rows and 688 confirmation rows. The script verifies orthogonality and checks the executed data against the matrix. An initial confirmation on seeds 201–204 found a missing cycle fallback in the dense benchmark. Both implementations now use a feasible fallback. The affected dense cases were rerun as regression checks before starting the new study.

## Analysis

The [smaller-is-better Taguchi score](https://support.minitab.com/en-us/minitab/help-and-how-to/statistical-modeling/doe/supporting-topics/taguchi-designs/what-is-the-signal-to-noise-ratio/) is −10 log₁₀(mean(y²)). Larger scores favor small responses and penalize large outliers. For fits y is wall time in milliseconds. For calibration y is the RMSE across angles and draws. A failed inversion incurs a conservative π-radian error per angle, and the raw data also give the failure count and valid-only error. Scores are comparable within each workflow. The [effects table](effects.csv) gives the average score by factor level. The [forecasts](forecast.csv) are saved before confirmation. The first model is additive on the dB scale, linear in probe and log shot budget with categorical schedule. A second model treats all levels categorically, allowing a middle optimum. These are identical for binary controls. L4 aliases each main effect with a two-factor interaction. L9 also aliases interactions. Repetition reduces noise without resolving aliasing.

[Confirmation cells](cells.csv) report observed dB and RMS responses. [Model checks](validation.csv) compare the frozen forecasts with the full grid and give prediction error in dB, recommended and best measured rows, and their RMS ratio. Calibration includes comparisons at each fixed shot budget. A separate exploratory check fits additive and pairwise models on the full grids for seeds 301–302 and scores them on 303–304. This separates interaction checks from the original screening forecast. Four confirmation instances per family give limited precision. Small ranking differences are not evidence of a universal winner. A full grid of binary controls has no physical center point. The L9 includes middle numeric levels and tests curvature there.

## Confirmed results

| Workflow | Frozen linear choice | Frozen level choice | Best confirmed row | Linear choice RMS | Best RMS |
|---|---|---|---|---:|---:|
| Fit | 111 | 111 | 111 | 5.78 ms | 5.78 ms |
| Angles, 8,192 shots | 202 | 102 | 102 | 0.04961 rad | 0.03627 rad |
| Angles, 32,768 shots | 212 | 112 | 112 | 0.02470 rad | 0.01812 rad |
| Angles, 131,072 shots | 222 | 122 | 122 | 0.01237 rad | 0.00905 rad |

The fit recommendation enables compact curvature, the bound-aware direction and the cap. This combination was absent from L4. It won on each confirmation seed after pooling external conditions. Removing the cap gives 7.10 ms RMS, removing the bound-aware direction gives 24.22 ms and removing the compact solve gives 20.33 ms. These are conditional comparisons at the winning row. The frozen additive model predicts all eight cell scores with 0.73 dB RMS error. In the separate split-seed follow-up, adding pair interactions changes prediction error from 1.32 to 1.33 dB. This supports a simple first model on this grid.

The calibration recommendation from level effects is 0.30 rad with ABBA at each budget. The straight-line model picks 0.45 rad with ABBA and incurs 36–37% more error. At the largest budget the winning combination was absent from L9 and won on each confirmation seed. Quadrupling the shots roughly halves the error with the balanced schedule. The estimate needs a strong enough reference to distinguish the two settings while retaining measurable parity means. A middle probe balances those effects. On the split-seed follow-up, score prediction error is 2.24 dB for linear, 1.94 dB for level effects and 0.98 dB with pairs. Interactions improve prediction of the whole response surface. The level model already selected the winning tested settings. The best continuous probe and robustness to nonlinear drift remain open.

## Measurement and checks

The fit uses the same persistent Rust worker and Python line search for all eight configurations. The dense pipeline transmits a Hessian and solves in SciPy. The compact pipeline returns a direction from Rust. These are end-to-end comparisons including communication. Layout compilation, data generation and scoring are outside timing. Every fit starts at zero. All configurations must satisfy the independent transfer-matrix projected gradient tolerance of 2 × 10⁻¹², the bounds, and within-instance agreement of couplings and held-out loss to 10⁻⁸. Timings are single-threaded on an M1 Max. Calibration uses Qulacs physical probabilities, checked against the Quantsim factorization, then synthetic noise and multinomial counts. Constant noise and ABBA linear drift are checked at population precision. No hardware or production policy is tested.

All 384 fits passed. Maximum independent residual was 8.78 × 10⁻¹³, coupling discrepancy 5.84 × 10⁻¹¹ and held-out loss discrepancy 3.98 × 10⁻¹³ nats per snapshot. All 36,864 calibration inversions succeeded. Maximum Quantsim versus Qulacs output probability discrepancy was 6.00 × 10⁻¹⁵. Maximum population angle error under ABBA was 4.39 × 10⁻¹⁵ rad across the modeled conditions. The initial dense fallback regression passed all 32 affected configurations. These checks concern the benchmark and use the existing release worker. No core changes were required.

## Reproduce

Use the [worker build](../../reference/README.md#reproduce) with the Qulacs and SciPy environment. The commands regenerate the CSV files in this directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
"$QPY" "$p/taguchi.py" design
"$QPY" "$p/taguchi.py" screen "$d/worker"
"$QPY" "$p/taguchi_model.py" freeze
"$QPY" "$p/taguchi.py" confirm "$d/worker"
"$QPY" "$p/taguchi_model.py" assess
```

The [sampler tuning study](SAMPLING.md) applies the same design to lookup width, memory and preparation work inside Quantsim.
