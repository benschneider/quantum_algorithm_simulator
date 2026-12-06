# Recover a noisy parity using fixed output constraints

5 December 2026 · experimental Quantsim core on a451a74 plus local changes · macOS arm64

The [model comparison](DIAGNOSIS.md) can identify a parity on dozens of physical bits. A single wrong bit reverses its sign. Some circuits also imply checks that every ideal shot must satisfy. Their violations give information about whether the target parity flipped. The native recovery plan infers the checks from the circuit, predicts the reliability of the corrected measurement and processes each shot. It uses no ideal parameter values, injected fault location or decoder to choose the correction. No shots are discarded. The target parity itself is chosen from the specified models before sampling.

## Predicted shot cost

The [sweep](recovery.csv) uses 12 dense binary encoders at 128 wires, with additional diagonal Clifford dressing. In the full-rank control all 128 logical bits vary. In the redundant version 12 logical bits stay fixed, giving 12 independent checks. The model has one hidden bit whose signed mean changes from zero to a known positive bias. We test the known zero baseline against the positive alternative. The target is selected from the inferred changing one-bit factor, using a dual map completed by physical unit columns. The shortest equivalent parity is found by exhaustive enumeration of all 4,096 representatives. In the redundant models the initial mask weighs 41–71 and the shortest weighs 41–47. Full-rank models have no equivalent alternatives.

For a 0.04 ideal mean shift, the table gives the first power-of-two shot count reaching 90% detection probability at ≤1% false-positive probability per prespecified test. Each entry is the upper median of 12 individual budgets (seventh sorted value). This is a fixed sample size calculated using [binomial tails](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.binom.html). It excludes estimation of the baseline and the noise rate. Counts above the sampling budget are predictions.

| Physical flip rate | Full rank, any strategy | 12 checks, original | 12 checks, shortest | 12 checks, corrected |
|---:|---:|---:|---:|---:|
| 0% | 8,192 | 8,192 | 8,192 | 8,192 |
| 1% | 131,072 | 131,072 | 65,536 | 16,384 |
| 2% | 2,097,152 | 2,097,152 | 524,288 | 65,536 |
| 3% | 33,554,432 | 16,777,216 | 2,097,152 | 262,144 |

The three right-hand columns process exactly the same shots in the empirical check. At 1% noise their median signal retention is 0.301, 0.419 and 0.748 respectively. At 3% these values fall to 0.025, 0.070 and 0.186. The relative advantage grows while absolute sensitivity deteriorates. No correction gain occurs without checks for these rates. The full-rank and redundant models have different ideal supports.

## Why the correction works

Write an ideal output as y = b + Bz over the binary field. The columns of B are the inferred output masks. Rows of H spanning the annihilator of B give fixed checks Hy = Hb. On an observed string v = y + e, the violated checks are s = H(v+b) = He, independent of y. For target mask w the observed sign differs from the ideal sign by (−1)^(w·e). For each possible syndrome s, compute the joint probabilities of s and the two target error signs. Call their difference d(s). Flipping the observed parity exactly when d(s) < 0 maximizes sign retention among corrections that multiply the observed sign by a ±1 function of s. The corrected mean is the ideal mean times Σ|d(s)|. This factor applies to every ideal distribution in the affine space. The estimator retains residual attenuation. Dividing by a tiny attenuation can amplify variance substantially.

A fixed equivalent parity w + Hᵀt, with the known offset sign accounted for, is a special case of a sign correction depending on s. Thus even the shortest equivalent parity cannot outperform the optimal hard decision in expected sign retention for the assumed error channel. In a full-rank space H is empty and an independent symmetric error rate p ≤ 1/2 gives the usual (1−2p)^weight. For the full-rank single-bias fixture, all other parity moments are unchanged. The two hypotheses then have a likelihood ratio depending only on that single parity. These statements concern the specified model and hard decisions. Soft decisions may use additional information in the confidence of each syndrome.

LinearParityPlan::recovery takes a packed output mask, a common physical flip rate and a state budget. Binary elimination finds H. A nonnegative dynamic program convolves the independent physical flips into the joint syndrome and target error table. Identical physical flip patterns are combined, preserving correlations between overlapping requested rows. For h checks and m distinct patterns the convolution takes O(m 2ʰ) work and uses 16 × 2ʰ bytes for the temporary probability table. At h = 12 this is 64 KiB. The retained plan stores the check masks and one decision per syndrome. A shot needs packed parity operations and one lookup. Planning rejects oversized tables and invalid masks. The caller controls the state allowance. Automatic solver selection and the sampling sequence remain unchanged.

An independent Python calculation enumerates w + Hᵀt and computes the inverse Walsh transform of their attenuations to obtain d(s) in a separately constructed check basis. The largest discrepancy in Σ|d(s)| across the sweep was 2.78 × 10⁻¹⁵. Native and WebAssembly tests enumerate all physical errors on a small case including shared wires, repeated patterns, an affine offset, all masks, ties and rates above one half. A 66-bit fixture recovers three-bit majority across a word boundary. The broad sweep draws 18,874,368 physical shots across 12 encoders, two ranks, four rates and three biases. Each case has 64 batches of 1,024. All total positive counts and batch rejection counts pass conservative per-check binomial tail checks. The strategies share data, so their outcomes are paired.

## Held-out detection experiment

After choosing the 16,384-shot budget on the sweep, the [confirmation](confirm.csv) used 12 fresh encoders and fresh PRNG seeds at 1% noise with 12 checks. Each encoder has 64 batches under each hypothesis, giving 768 tests of a 0.04 shift and 768 null tests. This uses 25,165,824 simulated physical shots. The known-direction threshold is identical across strategies and set in advance from the null binomial distribution. The exact false-positive probability under the model is 0.975% per test. Observed frequencies fluctuate.

| Strategy | Predicted detection | Detected shifts | Observed detection | False positives |
|---|---:|---:|---:|---:|
| Original parity | 20.2% | 171 / 768 | 22.3% | 10 / 768 |
| Shortest equivalent parity | 42.7% | 320 / 768 | 41.7% | 5 / 768 |
| Syndrome correction | 93.5% | 726 / 768 | 94.5% | 9 / 768 |

The prediction averages the powers for the 12 different encoders. The same simulated physical shots feed all strategies. Median recovery construction for 12 checks in the original sweep was 0.44 ms, excluding quantum plan construction and sampling. No device was used.

## Scope and reproduction

The checks must hold for both hypotheses. Here both are parameter points in one circuit family. A gate fault that breaks an assumed check can be misclassified as readout noise. Keep raw results when investigating such faults. The model assumes known, stationary, independent symmetric physical errors and a known null mean. Calibration, correlated or asymmetric errors, drift, unknown change direction and selecting a witness using the test shots would change the statistical problem. The 12 checks are deliberate redundancy. This experiment does not recover a generic dense parity in a full-rank output. For related work on adding redundancy, see [Hicks et al., Active readout-error mitigation](https://doi.org/10.1103/PhysRevA.105.012419). This prototype uses constraints already implied by the circuit.

Use the [worker build](../reference/README.md#reproduce), Qulacs 0.6.14, NumPy 2.4.6 and SciPy 1.17.1. Qulacs is a dependency of the fixture module. The independent numerical reference here is the Walsh calculation. The target is selected from model probabilities before the shot experiment.

```sh
"$QPY" "$p/latent_recovery.py" "$d/worker"
"$QPY" "$p/latent_recovery.py" "$d/worker" confirm
```

The [fault and drift study](AUDIT.md) tests violations of these assumptions and derives the checks shared by two circuit models.
