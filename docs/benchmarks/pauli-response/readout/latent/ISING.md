# Sampling equilibrium spins by conditioning on loops

2026-12-05. A classical Ising ladder is a useful independent test of the [rare-event calculation](REPEATER.md). Each bond prefers its neighboring spins to agree or disagree. On a frustrated square these preferences conflict. The question is whether we can generate equilibrium configurations and compute every bond correlation when independent bond choices almost never form a consistent spin configuration.

## Encoding

On a connected graph without an external field let the dimensionless coupling of edge e be Kₑ and the spins be ±1. Generate independent disagreement bits dₑ with odds exp(−2Kₑ), using one Ry rotation with angle 2 arctan(exp(−Kₑ)) per bond. Require even parity around each independent cycle. These conditions are necessary because walking around a loop returns to the starting spin. They are sufficient because they make the parity along any path independent of the route. A fair root bit then determines every spin by path parity, with two spin assignments per consistent bond pattern.

The independent probability of a consistent pattern is exp(Σ Kₑ sᵢsⱼ) / ∏(2 cosh Kₑ). Conditioning and choosing the root gives the Gibbs distribution. Hence log Z = log 2 + log P(checks pass) + Σ log(2 cosh Kₑ). The mean of 1−2dₑ under the condition is the bond correlation and equals ∂ log Z / ∂Kₑ. On the open ladder each square supplies one independent check. A ladder of 80 columns has 160 spins, 238 bonds, 79 checks and 239 circuit wires including the root.

## What the engine does

`ParitySampler::conditioned` groups partial assignments by the remaining parity checks they must satisfy. It discards impossible assignments and sums the remaining weights in log space. For each surviving state it retains the possible previous states and their relative weights. Walking backward with random choices yields one complete conditional draw. Distributing weight over all predecessors instead gives all original factor marginals in one backward pass. The same trace supports both operations. Conditional factors can be correlated, so drawing them independently from the marginals would give the wrong joint distribution.

The API uses a separate seed, integrates modeled readout flips and leaves the existing sampler and automatic selection unchanged. Impossible events return None and budget exhaustion returns an error. Limits bound states per layer and transition work, including factors outside the condition. Storage includes predecessor edges across all layers. The contraction uses binary64 source CDFs and conditional weights, so extremely small individual bins may round away. Log accumulation protects products of representable probabilities. Cost depends on the ordering and the number of unresolved checks. A ladder visited along its length leaves at most one unresolved parity bit. Wide separators can require exponentially many states.

## Measurements

[Raw timings](ising_bench.csv) use seven fresh single-threaded release workers per case on an Apple M1 Max. The table gives medians for fully frustrated ladders with a negative lower rail and seeded coupling magnitudes in [1.4, 2.2]. The other timing series has random signs. Setup includes circuit analysis, source probabilities and the conditional trace. The marginal pass includes result allocation. Sampling includes checking every constraint and updating a digest. Times exclude process startup and input parsing. RSS covers the complete worker process.

| Spins | Independent acceptance | Peak states per layer | Setup (ms) | All marginals (µs) | 8,192 draws (ms) | Peak RSS (MiB) |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 1.03e-05 | 2 | 0.082 | 1.50 | 3.39 | 2.50 |
| 32 | 6.35e-12 | 2 | 0.138 | 2.42 | 6.89 | 2.66 |
| 64 | 9.13e-24 | 2 | 0.289 | 4.46 | 13.76 | 3.05 |
| 128 | 1.99e-47 | 2 | 0.739 | 8.46 | 27.49 | 3.66 |
| 160 | 1.44e-59 | 2 | 1.001 | 8.79 | 34.97 | 3.75 |

[Independent checks](ising_check.csv) span positive, random-sign and fully frustrated bonds at 3, 5, 16, 32, 64 and 80 columns. A four-state spin transfer matrix computes log Z, all bond means and the endpoint correlation. For each case 32,768 conditional draws are checked for loop consistency, spin means, bond means and the endpoint mean. The script specifies the variance-dependent statistical tolerances. Through five columns it also compares the full conditioned Qulacs distribution with direct Gibbs enumeration and checks the sampled histogram.

Across 18 cases the maximum absolute log Z error was 8.53e-14 and the maximum absolute posterior mean error was 1.38e-14 over every bond and root. The worst absolute Qulacs versus enumerated probability discrepancy was 4.44e-16. All 589,824 sampled configurations satisfied all loop checks. The largest sample mean discrepancy used 47.6% of its tolerance. The frustrated 160-spin case retained 794 predecessor edges with 952 candidate transitions.

Classical equilibrium sampling is well established, including [Thomas and Middleton's exact sampler for planar spin glasses](https://arxiv.org/abs/0906.5519). A transfer matrix is especially well suited to ladders. This experiment establishes reuse of a general quantum readout calculation on a classical problem. It measures neither a speed advantage over dedicated solvers nor a quantum advantage. It covers static zero-field equilibrium on narrow open ladders. No dynamics or general two-dimensional scaling was tested.

Use the [worker build](../reference/README.md#reproduce) and the Qulacs environment.

```sh
"$QPY" "$p/latent_ising.py" "$d/worker" check
"$QPY" "$p/latent_ising.py" "$d/worker" bench
```

The [blind inverse experiment](INVERSE.md) uses these derivatives to infer hidden couplings from independent spin snapshots.
