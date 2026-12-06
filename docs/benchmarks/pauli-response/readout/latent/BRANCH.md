# Distinguish a coherent rotation from a random readout flip

5 December 2026 · experimental Quantsim core on a451a74 plus local changes · macOS arm64

The [audit](AUDIT.md) found two causes with identical computational measurement distributions. Suppose every ideal shot satisfies fixed checks, and a Pauli operator P flips at least one check. A final rotation about P by θ gives the same computational probabilities as a random flip of its output mask with probability sin²(θ/2). A known rotation about P immediately before readout lets the two coherent amplitudes interfere. For a single-wire X error this needs one Rx quarter-turn. The next measurement has a signed signal proportional to sin θ. A stochastic readout flip applied after that quarter-turn leaves the signal at zero. The suspect direction is specified before testing.

## Simulated experiment

The [sweep](branch.csv) uses 12 fresh dense binary encoders on 128 wires, each with 12 fixed checks. The angle is ±0.12 rad, corresponding to a random flip probability of 0.003596. Each wire also has a 1% independent symmetric readout error. The circuit has 116 independent encoded X rotations. A randomly selected wire with a nonzero syndrome is supplied as the suspect. Each strategy uses 64 batches of 2,048 shots per encoder. The two-sided binomial test of zero signed mean has a 0.971% false-alarm probability per prespecified test with balanced outcomes. Nominal power averaged over the encoders is 88.68% for either rotation sign. All alerts for the two calibrated coherent cases had the correct sign.

| Condition | One quarter-turn | Randomly reverse probe | Randomly reverse suspect |
|---|---:|---:|---:|
| Coherent +0.12 rad | 690 / 768 | 690 / 768 | 678 / 768 |
| Coherent −0.12 rad | 681 / 768 | 678 / 768 | 686 / 768 |
| Matched random readout flip | 10 / 768 | 8 / 768 | 6 / 768 |
| Random flip and 1.5% background noise | 7 / 768 | 13 / 768 | 4 / 768 |
| Random flip and probe magnitude error | 673 / 768 | 3 / 768 | 5 / 768 |
| Random flip and probe offset error | 690 / 768 | 679 / 768 | 7 / 768 |
| Coherent +0.12 rad with both probe errors | 673 / 768, wrong sign | 9 / 768 | 666 / 768, correct sign |
| Random flip and error specific to suspect reversal | 6 / 768 | 10 / 768 | 676 / 768 |

Entries count alerts. Every alert in a random-flip row is a false attribution of coherence. The magnitude error increases the absolute probe angle by 0.12 rad. The offset adds 0.12 rad to either probe direction. In the combined signal case the offset is −0.12 rad and the magnitude error is +0.12 rad. The reversal error adds an unwanted +0.24 rad X rotation only in the arm with the suspect reversed. This illustrates a failure mode of the control. The comparisons share some shots across strategies. The random choice of arm is independent of the state. Each test uses 2,048 shots total across its settings. Tests are reported individually, with no claim of a joint false-alarm rate over the table.

## Why a small calculation is enough

Let H be the matrix of fixed checks and b the reference offset. Define the syndrome s = H(y+b) of a measured output y. The reference state lies entirely in the zero-syndrome sector. For a Pauli P with flip mask v, the shifted state lies entirely in sector d = Hv. When d is nonzero the sectors have disjoint computational support. After two consecutive rotations about P, of angles θ and α, their populations are cos²((θ+α)/2) and sin²((θ+α)/2). This follows from P² = I. It holds for arbitrary amplitudes and phases inside the reference sector. With no probe, a random flip with probability sin²(θ/2) has identical populations and the same full computational distribution. With α = −π/2 the coherent imbalance is sin θ. For a stochastic flip after the probe the two populations remain balanced. An incoherent Pauli channel about the same axis before the probe also leaves them balanced.

Write p(s) for the syndrome probability under the additive readout noise. The two branch distributions are p(s) and p(s+d). ParityRecoveryPlan::branch_readout returns a classifier that selects the more likely branch with equal priors. It pairs ties oppositely so its sign f satisfies f(s+d) = −f(s). The contrast C = ½Σ|p(s)−p(s+d)| is their total variation distance. The expected sign is C times the ideal population imbalance. This classifier maximizes contrast among bounded signed functions of the syndrome under the assumed noise. It need not be optimal on the full output string. For another additive noise distribution independent of the ideal output, contrast may change, while a balanced population still gives zero mean by antisymmetry. No symmetry of individual noise probabilities is needed for that cancellation. The implementation borrows the existing probability table, scans it once per proposed flip and makes no additional table allocation. It declines d = 0 and reports zero contrast for indistinguishable syndrome distributions. It never assumes that a nonzero syndrome identifies a unique Pauli axis.

Let m be the commanded probe magnitude including a common magnitude error and b′ its common additive angle offset. The single setting gives C cos(θ+b′−m). Randomly applying b′−m or b′+m and reversing the recorded sign in the second arm gives C sin(θ+b′) sin m. Reversing the suspect via an anticommuting Pauli on either side of the isolated rotation, with the same probe b′−m in both arms, gives C sin θ sin(m−b′). In the single-wire simulation the conjugation is Z Rx(θ) Z, implemented with S² on either side. These formulas use ideal control operations and the same channel in both arms. An extra independent flip along v multiplies each mean by 1−2q. An angle error specific to one arm breaks the cancellation. An unknown gate inside a longer circuit may be inaccessible to this control. A nonzero signal supports a coherent component under the stated assumptions. It cannot uniquely attribute a faulty component or exclude all other noise models. Related background includes [robust phase estimation for gate calibration](https://arxiv.org/abs/1502.02677).

## Checks and reproduction

Four additional 12-wire encoders use physical Qulacs distributions to verify the unprobed equality and the means of all three arms in every condition. The wide check uses an independent Walsh calculation of the syndrome distributions. Maximum numerical discrepancy across these checks is 3.00 × 10⁻¹⁵. All sampled sign totals and batch rejection counts pass conservative binomial tail checks. A separate [mixed sweep](branch_mixed.csv) uses 48 circuits of 6, 10 or 14 wires with noncommuting rotations, phase gates, random CNOT encoders, fixed output offsets and multi-wire Pauli suspects. For each, six settings test the whole noisy syndrome distribution against Qulacs, with maximum difference 1.00 × 10⁻¹⁵. The suspect mask is selected to shift the syndrome. Rust and WebAssembly tests enumerate all masks and physical error patterns on a small affine fixture with overlapping rows, including ties, offsets and invalid masks. No hardware or unknown-axis search was tested. The Rust API supplies the classical classifier. The benchmark constructs the probe circuits. Automatic dispatch is unchanged.

Use the [same environment and worker build](RECOVERY.md#scope-and-reproduction).

```sh
"$QPY" "$p/latent_branch.py" "$d/worker"
"$QPY" "$p/latent_branch_mixed.py" "$d/worker"
```
