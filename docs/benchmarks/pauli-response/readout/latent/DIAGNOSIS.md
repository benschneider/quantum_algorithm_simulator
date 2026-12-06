# Find a measurement that distinguishes two circuit models

5 December 2026 · research prototype on a451a74 plus the local linear parity planner · macOS arm64

Given two circuit descriptions and a parameter point, can we find a concrete measurement on which they disagree? The [Rust planner](README.md) supplies a small set of probability tables and binary maps for each model. The [comparison prototype](../latent_compare.py) receives just these objects. It can return a physical parity mask and its predicted signed mean in each model. On a device this would mean taking the XOR of the indicated bits in each shot. The experiment evaluates ideal model probabilities. It uses no device data.

## Locate a change within hidden groups

The [second generator](../latent_diagnosis.py) draws invertible binary matrices by rejection sampling and dresses the encoded generators with random CZ gates, including Pauli signs. Blocks have one to three randomly assigned wires. The generator is separate from the earlier random CNOT walk. Both generators are in-house. The comparison receives neither logical labels nor the injected gate. The verifier uses the labels to score the exact set of affected groups. It checks witness predictions with Qulacs in the logical coordinates and additionally in the full physical state at 12 wires.

In reference coordinates, join groups touched by each candidate factor. The two distributions then factor over the resulting common regions. Within a region, test each original group i for the identity Q = P_i × Q_rest using all local parity moments. Here P_i is the original marginal, Q is the candidate, and rest means the remaining coordinates of the region. Equality means the group kept its distribution and stayed independent. This includes a test of dependence even when the marginal stays the same. Each region has a 12-bit allowance. The reference map must be square and invertible. The candidate map can have dependent columns.

| Hidden edit | Trials | Correct affected set | Interpretation |
|---|---:|---:|---|
| Local rotation | 36 | 36 | One group changes |
| Pair coupling | 36 | 36 | Two groups change |
| Three-body phase followed by a local rotation | 36 | 36 | Only a three-bit logical parity changes |
| Terminal diagonal phase | 36 | 36 | Computational probabilities stay fixed |
| Opposite rotations | 36 | 36 | Structural merge, unchanged distribution |
| Zero-angle coupling | 36 | 36 | Structural merge, unchanged distribution at this point |

[Raw localization results](diagnosis.csv) cover 12 encoders at each of 12, 48 and 128 wires, reused across edits. The largest witness mean error was 7.85 × 10⁻¹⁴. The three-body fixture starts from a uniform superposition. The diagonal rotation and final quarter turn convert its phase to one parity bias of magnitude |sin θ|. Its encoded mask was recovered exactly in all 36 cases. At 128 wires the mask weighs 54–76. Every marginal omitting any required bit is uniform. The structural test alone would flag both cancelling and zero rotations. The numerical threshold for an affected group is 10⁻¹⁰. A group label here describes a change in the distribution and cannot establish a unique faulty gate.

## Compare two entirely different encodings

Large common regions can be avoided for the question of distribution equality. Suppose P factors in one invertible coordinate system A, and Q factors in another B. Compare all factor marginals of P and Q in A, and again in B. If the marginals match in A, entropy subadditivity gives H(Q) ≤ Σ H(Q_Ai) = Σ H(P_Ai) = H(P). The same argument in B gives the reverse inequality. Equality in subadditivity means Q is itself independent in A, hence Q = P. The converse is immediate. Entropy is invariant under bijections. This argument also covers zero probabilities. It only requires the two product decompositions, with no assumption about their alignment.

Consequently a difference has a witness among the parity masks spanning a single factor in either dual basis. Each marginal is determined by its binary Fourier coefficients. For each mask the other model's mean is a product of local table transforms and an offset sign. Test at most Σ(2ʳ−1) masks summed over factor ranks r on both sides. No common region is enumerated. The strongest tested witness may be weaker than the best unrestricted parity. This method detects a change and yields a witness. The regional method above additionally localizes affected reference groups.

For an approximate comparison let M = (P+Q)/2. With natural logarithms, define D_A = Σ[H(M_Ai) − H(P_Ai)], and define D_B analogously using Q in B. Subadditivity bounds H(M)−H(P) by D_A and H(M)−H(Q) by D_B. Their sum bounds twice the Jensen–Shannon divergence, which is at least TV(P,Q)² by applying Pinsker to each distribution against M. Thus half the largest absolute tested mean gap is a lower bound on total variation, and min(1, √(D_A+D_B)) is an upper bound. These are exact mathematical statements. The binary64 entropy estimate can suffer cancellation at small differences. It discards nonpositive reconstructed probabilities after a rounding check and clamps a negative radicand to zero. It provides no rigorous numerical certificate. Related literature includes [Daskalakis and Pan on local marginals in graphical models](https://arxiv.org/abs/1612.03164). Their stated Bayesian network bound uses a shared graph. We make no priority claim for the entropy argument.

The [stress test](../latent_two_sided.py) compares a physical uniform product with a densely encoded product. One hidden bit has bias 0, 0.04 or 0.6. For bias b and hidden mask w the physical probabilities are 2⁻ⁿ(1+b(−1)^(w·x)). All physical single-bit means agree, and w is the only changed nonconstant moment. The verifier checks the formula against every Qulacs outcome at 12 wires. At larger widths the reference is the analytic distribution. The comparator sees only planner outputs.

| Wires | Cases | Common region over 12 bits | Distinct parity probes | Median comparison |
|---:|---:|---:|---:|---:|
| 12 | 36 | 0 | 23–24 | 0.77 ms |
| 48 | 36 | 36 | 96 | 5.83 ms |
| 128 | 36 | 36 | 256 | 33.55 ms |

[Measurements](two_sided.csv) include Python dual construction, moment queries and entropy estimates, excluding Rust plan creation, process startup and verification. One timing per case. All 72 changed cases recovered the withheld parity exactly. All 36 uniform controls agreed to rounding. Maximum discrepancy across the checked gaps and small physical probabilities was 1.12 × 10⁻¹⁶. At bias 0.04 the true TV is 0.02, the witness attains the lower bound 0.02 and the entropy estimate gives about 0.0245 as the upper bound. A separate 192-case exhaustive check uses arbitrary small product tables with zeros, random offsets and unrelated invertible maps through nine bits. It checks both TV bounds and the witness against full enumeration, with maximum mean discrepancy 2.23 × 10⁻¹⁶.

## Scope and reproduction

This is a comparison of specified ideal computational measurement distributions at one parameter point. A phase change can be invisible. The two-sided prototype requires both maps to be square and invertible. General XOR factors can overlap, so a product decomposition in bijective coordinates needs to be established first. High-weight parity signals are sensitive to readout noise. With independent flip rate e, weight k attenuates the mean by (1−2e)ᵏ. No hardware sensitivity, finite-shot detection or advantage over competing tools is established here. The methods are Python experiments over Rust outputs and leave dispatch unchanged.

Build the [worker](../reference/README.md#reproduce) and use Qulacs 0.6.14 and NumPy 2.4.6 with single-threaded numerical libraries.

```sh
"$QPY" "$p/latent_diagnosis.py" "$d/worker"
"$QPY" "$p/latent_two_sided.py" "$d/worker"
```

The [noisy readout study](RECOVERY.md) checks the shot budget and uses fixed output constraints to recover sensitivity when the physical output is redundant.
