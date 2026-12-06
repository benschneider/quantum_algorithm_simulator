# Calibrate simultaneous controls with a known fault model

5 December 2026 · experimental Quantsim core on a451a74 · exact means in simulation

On the [18-wire ladder](FAULTS.md), the compiler schedules four groups of four controls. Each group probes every other edge on one rail. The other rail is measured at the same time, capturing leakage between the rails. All 16 controls can be calibrated with four positive probe settings when a zero-target reference is available. The fitted response can then be reused while the errors on the eight added gates remain stable. Measuring an unknown vector uses one further setting. A setting is a distinct configuration and usually requires many shots.

| Calibration method at zero background | Probe settings | Largest discrepancy from Qulacs tangent |
|---|---:|---:|
| Isolated two-sided shifts | 32 by construction | — |
| Grouped two-sided shifts | 8 | 2.87 × 10⁻¹⁴ |
| Grouped positive shifts with oddness certificate | 4 | 2.89 × 10⁻¹⁴ |

The [physical check](batch_check.csv) compares every entry of the 16-by-16 matrix at five fault scales from zero to 1 rad. The independent reference is the analytic state tangent computed by Qulacs using each isolated slot at π and the zero state of the faulty circuit. The grouped settings use ±π/2 or +π/2. The 32-setting count is the standard two-sided baseline for 16 individually addressable unit-frequency parameters. An isolated baseline exploiting the same oddness needs 16 settings. Grouping contributes a factor of four in either comparison. The number of configurations alone leaves total shot cost open.

## Correction and drift

The [drift test](batch_drift.csv) draws 48 independent fault profiles and hidden vectors with 16 signed offsets each (uniform magnitudes 0.03–0.09 rad). Each of eight faulty gates has sequential X, Y and Z error rotations whose three angles have norm 0.1 rad. Calibration uses the initial faults. Measurement adds an independent direction of the listed norm to each gate's error vector. This is additive drift, so larger drift also increases the typical final error magnitude. All readings are exact expected scores. The raw estimator uses the ideal score directly. The correction solves the linear system with the measured response matrix.

| Added drift per gate (rad) | Raw RMS (rad) | Four probes at known zero | Eight probes around unknown offsets |
|---:|---:|---:|---:|
| 0 | 0.003706 | 0.000349 | 0.000293 |
| 0.01 | 0.003725 | 0.000509 | 0.000485 |
| 0.05 | 0.004150 | 0.001901 | 0.001911 |
| 0.10 | 0.005251 | 0.003751 | 0.003769 |
| 0.20 | 0.008277 | 0.007450 | 0.007478 |

RMS is pooled over 768 components. The known-zero protocol sets all targets to zero before applying known positive probes. Its response at zero is exact within rounding, and its correction for finite offsets is linearized. The last column tests a harder protocol. Each calibration pulse adds a known shift to the unknown operating offsets. No true angle enters the fit. It takes the two-sided difference and fills the same sparse matrix. This protocol is empirical because background targets can activate dependencies absent at zero. All shifts are assumed accurate and the modeled faults are fixed throughout the calibration sweep. The unknown offsets remain constant during the in-place sweep. A real device may have shift-dependent faults, readout bias or leakage. There is no finite-shot or hardware result in this table. We have no optimality claim for the schedule.

## How the compiler chooses groups

CalibrationPlan::design partitions target and nuisance slots as in RealReadout::with_nuisance. Each active slot receives the union of the parity rows in the nuisance classes of its pulses, including tied or canceling pulses. All other derivatives at zero targets are structurally zero. For the needed rows, the compiler scans the input-frame generators backward. It tracks a conservative span of generators that could enter a Pauli expansion with only that target and the nuisance active. A generator commuting with the initial observable and each reached generator commutes with every possible branch. A different target that could fail this test conflicts with the current probe. Conversely, adding any set of unmarked targets preserves the required expectations by backward induction. The scan uses precomputed anticommutation bits, with no enumeration of Pauli paths. Greedy grouping checks conflicts in both directions. It guarantees equality of requested marginal means for arbitrary finite probes at zero background with fixed nuisance. It gives no guarantee about joint shot correlations or minimal group count.

Two additional certificates simplify derivative measurements. When a slot's generators are identical up to sign and commute through intervening nuisance pulses, their signed scales sum to a single effective frequency w in magnitude. The usual two-sided shift rule then applies. When all the slot's masks occupy one nonzero coset modulo the nuisance span, reversing its angle reverses each required parity mean. To see this, expand amplitudes by the number of target sine factors. Even terms lie in the nuisance span and odd terms in the shifted coset. Each requested parity connects the two cosets, so only odd cross terms contribute. With both certificates, the derivative at zero is w times the mean at π/(2w), for w positive. Missing certificates leave the finite-probe grouping available. Related work studies [general shift rules](https://doi.org/10.22331/q-2022-03-30-677) and [causal restrictions on frequencies](https://arxiv.org/abs/2610.38322). These are related principles and we make no priority claim.

[Mixed checks](batch_mixed.csv) use 96 fresh circuits with four independent slots, sometimes with a fifth pulse tied to the first, on 4, 6 or 9 wires. The reference search succeeds on 90. We add 0–2 random Pauli faults at arbitrary positions. The planner groups 360 slots into 292 batches across the 90 circuits, with a reduction in 60 circuits. It certifies a single frequency for 318 slots and oddness for 307. A dense state and tangent calculation checks grouped finite means against isolated means, oddness against sign reversal, and certified derivatives against all parity derivatives, including the excluded zeros. Maximum discrepancies are 7.22 × 10⁻¹⁵, 7.11 × 10⁻¹⁵ and 1.07 × 10⁻¹⁴ respectively. This distribution has much less parallelism than the ladder.

## Reproduce

Use the worker and design JSON from the [reference setup](README.md#reproduce).

```sh
"$QPY" "$p/calibration_ladder.py" "$d/worker" "$d/design.json" check
"$QPY" "$p/calibration_ladder.py" "$d/worker" "$d/design.json" drift
"$PY" "$p/calibration_mixed.py" "$d/worker"
```

The [equal-shot comparison](BUDGET.md) charges for calibration, measures reuse and drift, and verifies the risk with physical bit strings.
