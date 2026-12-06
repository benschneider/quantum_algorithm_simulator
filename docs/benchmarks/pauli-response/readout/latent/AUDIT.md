# Keep a circuit change visible during readout correction

5 December 2026 · experimental Quantsim core on a451a74 plus local changes · macOS arm64

A [readout correction](RECOVERY.md) can erase a genuine circuit change when it relies on a check that the change violates. A three-bit repetition example makes this concrete. The reference outputs 000 or 111. A deliberate flip of the first bit produces 001 or 110 (wire zero is the rightmost displayed bit). Majority vote restores the first bit to its old value. The reference syndrome records a violation. Only the agreement of the other two bits holds across both circuits. Using that shared constraint preserves the change of the first bit.

## Two distinct tasks

For a specified pair of models, LinearParityPlan::common_recovery computes all shared fixed affine checks. Write their ideal outputs as b₀ + B₀z and b₁ + B₁u. A valid check is orthogonal to the columns of B₀ and B₁ and to b₀ + b₁ over the binary field. These conditions are necessary and sufficient on the two affine spaces. Elimination on the combined columns gives the maximal check space for their affine hull. The existing recovery then has the same multiplicative attenuation for both models, so it scales their signed mean difference by a known factor. The method uses the model descriptions without inspecting the shot data. The caller must align output meanings. The API verifies equal output counts and physical noise pattern multiplicities. A larger affine hull can reduce the available checks to zero. As before, the probability table size is exponential in the number of checks and subject to an explicit state budget.

For an unexpected change, ParityRecoveryPlan::diagnose returns the raw bit, corrected bit and violated check mask together. The predicted syndrome probabilities are also available. A reference check can be useful for monitoring even when it is unsuitable for correcting the candidate. The retained syndrome marginal adds eight bytes per state (32 KiB at 12 checks). The existing corrected method returns the same bit as before. Both APIs are opt-in and leave the sampler untouched.

## Deliberately break the assumptions

The [exploratory sweep](audit.csv) uses 12 encoders on 128 physical wires with 116 independent rotations about encoded X strings. The remaining 12 logical bits stay fixed. One selected parity has signed mean 0.6. A terminal Rx on one physical bit moves 4% of probability mass to a disjoint affine coset. This equals a classical random bit flip in the computational readout distribution because the two branches have disjoint support. We choose either a bit inside the target parity or a bit outside it. A third change stays inside the support, rotating the target logical bit further. A drift control changes the readout rate from 1% to 1.5% with the circuit unchanged. Each case uses 64 batches of 4,096 noisy shots per encoder. The known null is the reference circuit with 1% independent symmetric readout errors.

| Edit | Ideal target mean drop | Inferred drop using reference checks | Inferred drop using shared checks |
|---|---:|---:|---:|
| Flip inside target | 0.04800 | 0.00845 | 0.04800 |
| Flip outside target | 0 | 0.00833 | 0 |
| Rotation within support | 0.04800 | 0.04800 | 0.04800 |
| Readout drift only | 0 | 0.14691 | 0.14691 |

These are predicted mean drops divided by the nominal attenuation, averaged over encoders. The reference correction loses about 82% of the first change and introduces an apparent shift in the second. Shared recovery uses 11 checks after either physical edit, preserving the correct target response. The drift row illustrates the dependence on the noise model. At 4,096 shots, a standalone two-sided target test at ≤1% false alarms detected the first change in 37/768 raw, 21/768 reference-corrected and 305/768 shared-corrected batches. A scan for unexpectedly frequent single-wire syndromes detected it in all 768 batches. For one encoder, two wires had the same syndrome, preventing unique wire attribution. The scan alone has little sensitivity to changes within the support and missed the broad drift on these encoders.

## Monitor using the reference alone

The monitor has four prespecified channels. Two-sided binomial tests check the raw target, the reference-corrected target and the number of shots with zero syndrome. A one-sided scan checks for excess counts at each distinct nonzero syndrome of a single physical flip. Allocate 0.25% false-alarm probability to each channel and divide the scan allowance equally among its distinct syndromes. The [Bonferroni inequality](https://www.itl.nist.gov/div898/handbook/prc/section4/prc473.htm) bounds the chance of any alert by 1% per fixed-size test when the specified null holds. It needs no independence between channels. It does require independent shots with known reference probabilities. The monitor receives no candidate check set, edit identity or location. It tests a preselected target. Report the two sample sizes separately. Repeated testing over time requires its own error budget.

The [held-out run](audit_confirm.csv) uses 12 fresh encoders and fresh streams after the monitor was chosen. Each encoder contributes 64 batches of 4,096 shots, pooled in nonoverlapping groups of four for the 16,384-shot analysis. These two columns reuse the same data.

| Held-out condition | Alerts at 4,096 shots | Alerts at 16,384 shots |
|---|---:|---:|
| Unchanged circuit and readout | 10 / 768 | 2 / 192 |
| Flip inside target | 768 / 768 | 192 / 192 |
| Flip outside target | 768 / 768 | 192 / 192 |
| Rotation within support | 237 / 768 | 186 / 192 |
| Readout drift only | 768 / 768 | 192 / 192 |

The empirical false-alarm fractions are 1.30% and 1.04%. These fluctuate around the model-based rate. The analytic bound refers to the probability per test. The check scan by itself identified the injected syndrome in all held-out single-wire cases. Every selected location in this held-out sample had a unique syndrome among the physical wires. The zero-syndrome count alerted on every drift case. A rotation within the support leaves the syndrome distribution exactly unchanged, so it needs a target measurement. The combined monitor trades some single-channel power for wider coverage. The reference-corrected target alone detected 363/768 held-out within-support edits at 4,096 shots using its own 1% allowance.

## Evidence and limits

A syndrome mismatch diagnoses disagreement with the specified circuit and noise model together. In the disjoint-coset fixture, increasing the error rate of one readout wire from p to p + q − 2pq produces exactly the same computational distribution as the terminal rotation with flip probability q and the original rate p. No number of these measurements can distinguish the two causes. Additional measurement settings or independent calibration would be needed. A change confined to unmonitored degrees of freedom can also remain invisible. The selected error family, strengths and planted redundancy limit generalization. No hardware, calibration fit or adaptive choice of targets is included.

Each sweep also includes four 12-wire encoders with four checks, verified against Qulacs for the full syndrome distribution under noise and the ideal target mean. The wide fixtures use an independent Walsh transform of equivalent parity masks to verify native syndrome probabilities, attenuation and expected shared response. Largest numerical discrepancy across both sweeps was 4.56 × 10⁻¹⁵. The empirical syndrome and target counts pass conservative binomial tail checks against their predicted probabilities. Native and WebAssembly tests additionally enumerate all 32 masks and physical error patterns across 64 pairs of five-bit affine spaces, including offsets, and check completeness, symmetry and attenuation. The previous held-out recovery experiment reproduced all seeded results excluding construction timings.

Use the [same environment and worker build](RECOVERY.md#scope-and-reproduction).

```sh
"$QPY" "$p/latent_audit.py" "$d/worker"
"$QPY" "$p/latent_audit.py" "$d/worker" confirm
```

The [quarter-turn experiment](BRANCH.md) tests a second setting that separates the coherent and stochastic models, including sensitivity to errors in the probe.
