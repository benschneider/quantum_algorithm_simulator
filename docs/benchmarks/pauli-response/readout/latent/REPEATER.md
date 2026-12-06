# Scheduling two links and evaluating rare deliveries

5 December 2026 · experimental Quantsim core on a451a74 plus local changes · macOS arm64

The [purification pilot](PURIFICATION.md) found a local measurement sensitive to correlations between error signs. Here we test whether they affect delivered Bell fidelity after a swap. Two pairs are produced on each of two links, one pair per time slot. Each link purifies its pairs by bilateral CNOT and accepts when the measured target bits agree. The two surviving pairs are swapped by a Bell measurement at the middle node. The final fidelity is the probability of the target Bell label after correcting the swap outcome, conditioned on both links accepting. We measure the endpoint Bell label in simulation and apply the Pauli frame by XOR. Operations on rejected branches can be deferred because they do not affect the success flags. This is a fixed four-slot attempt with no retry or buffering within the attempt. It models a protocol component, with [ReQuSim](https://doi.org/10.1103/PRXQuantum.5.010351) as related work on broader network simulation.

## A pairing invariant and its boundary

For slot i let pᵢ = sin²(θᵢ/2) for an X rotation on one half of the pair. For a link using slots i and j, the unnormalized accepted Bell populations are G = (1−pᵢ)(1−pⱼ) and B = pᵢpⱼ. The acceptance probability is G+B. After the swap, the corrected Bell error bit is the XOR of the two retained error labels. This can be seen by multiplying the measured ZZ of the inner halves by the endpoint ZZ. The product equals the two original link ZZs multiplied together. The XX label is fixed. Thus with perfect memories the probability of both acceptance and the desired Bell test is

**delivery × fidelity = G_left G_right + B_left B_right = ∏(1−pᵢ) + ∏pᵢ.**

It is independent of the pairing for each history, hence also for any common mixture of histories. Delivery alone includes the two cross terms and can change with the pairing. Sign correlations alone at fixed magnitude have no effect on these metrics. The single-pair X signal from the pilot does not enter the corrected Bell fidelity averaged over swap outcomes. This invariant is specific to this protocol and error axis. It concerns Bell overlap and does not imply identical delivered density matrices.

The [scheduling sweep](schedules.csv) uses a stationary symmetric two-state Markov chain over four slots. Probability of staying in the same state is (1+ρ)/2. The magnitude model switches between p = 0.02 and 0.25. The sign model switches between ±0.8 rad. Persistence ρ ranges from −0.8 to 1. Independent memory X flips occur on one half of each waiting pair at a rate per slot of 0%, 0.5% or 2%. The first raw pair on a link waits for its second pair. The purified pair waits until slot four. Purification and swapping are instantaneous. We enumerate 16 source histories and 16 memory flip configurations, with zero-weight cases allowed, and average unnormalized probabilities before conditioning. Each attempt consumes four input pairs. The consumption ratio is four divided by the delivery probability for repeated independent attempts. The three schedules assign the same time slots to the left and right links in different orders.

| Memory flips per slot | Schedule | Delivery | Delivered fidelity | Delivery × fidelity | Pairs per delivery |
|---:|---|---:|---:|---:|---:|
| 0% | LLRR | 63.86% | 94.41% | 60.29% | 6.26 |
| 0% | LRLR | 63.44% | 95.04% | 60.29% | 6.31 |
| 0% | LRRL | 63.48% | 94.97% | 60.29% | 6.30 |
| 2% | LLRR | 61.92% | 90.54% | 56.06% | 6.46 |
| 2% | LRLR | 59.69% | 92.42% | 55.17% | 6.70 |
| 2% | LRRL | 59.77% | 92.35% | 55.20% | 6.69 |

Rows use magnitude drift at ρ = 0.8. Alternating the links shortens the wait after purification and increases the wait before purification. The check can reject some errors accumulated before purification. After purification the stored pair has no further check before swapping. If a 92% fidelity floor is imposed at 2% memory noise, the two interleaved schedules qualify. LLRR delivers most often without the floor. LRRL has slightly higher delivery among qualifying schedules, and LRLR has the highest fidelity. These conclusions are conditional on the model. The rates are illustrative, with no device calibration, gate errors, losses or asynchronous generation. All 512 source and memory configurations across both models were checked against full eight-qubit Qulacs, with maximum discrepancy 7.78 × 10⁻¹⁶ in delivery and joint Bell probability. All 108 schedule rows were also checked via the individual analytic configurations and their weights.

## A general event probability primitive

ParitySampler::event computes the natural log probability of a specified pattern on selected output rows. It uses the same factor probabilities, affine offset and modeled readout flips as the sampler. It consumes no randomness. Compute success and success together with the desired output label separately. The conditional fidelity is the exponential of the difference of their log probabilities. Zero probability returns negative infinity. Conditioning on a zero-probability event is undefined. Budget exhaustion returns an error.

Each factor adds a binary mask to the output. A partial sum can survive only if its difference from the target belongs to the span of the remaining masks. Build a basis in reverse factor order so the span of every suffix is a coordinate subspace. Each pivot expires at the factor that introduced it. In a forward sweep discard states with a nonzero expired coordinate and merge identical residuals by log-sum-exp. The possible states at a cut lie in the intersection of the suffix span with a translate of the prefix span. If nonempty, this has the dimension of the intersection of the two linear spans. That dimension controls memory. This is a trellis contraction for one event. It does not enumerate the full probability table. The original source probabilities retain their binary64 CDF resolution. Small individual bins that have already rounded away cannot be recovered. The caller bounds states per layer and total transitions. Setup, source tables and two adjacent layers require additional memory. Ordering matters, particularly with shared readout noise. The current method uses the sampler's factor order and requires its original factors before lookup preparation.

## Wide chain with all links required to succeed

The [wide sweep](repeater.csv) purifies two pairs per link then swaps along a chain. This is a separate fixed-angle test with no memory noise or drift mixture. There are four physical qubits per link and one acceptance bit per link, plus two corrected endpoint labels. Regular inputs use p uniform in [0.005,0.035]. The deliberately rare case pairs one nearly clean input with one nearly flipped input on every link. It tests numerical range. It is an impractical network operating point. Each process builds one gate-level plan and evaluates 32 parameter vectors. Timings are medians over seven fresh processes, with evaluation time the median per vector including sampler preparation and two event queries. Peak RSS is the median whole-process peak. Probability and fidelity in the table describe the first vector.

| Links | Qubits | Inputs | Log delivery | Fidelity | Peak states | Plan build | Evaluation | Peak RSS |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 4 | 16 | regular | −0.133 | 99.89% | 4 | 0.036 ms | 4.02 µs | 2.52 MiB |
| 16 | 64 | regular | −0.641 | 99.27% | 4 | 0.081 ms | 13.25 µs | 2.78 MiB |
| 64 | 256 | regular | −2.638 | 97.18% | 4 | 0.396 ms | 56.46 µs | 3.31 MiB |
| 128 | 512 | regular | −5.218 | 94.78% | 4 | 1.249 ms | 124.27 µs | 3.94 MiB |
| 128 | 512 | rare | −885.411 | 97.47% | 4 | 1.245 ms | 124.00 µs | 3.94 MiB |

The rare delivery probability is about 2.96 × 10⁻³⁸⁵. Both ordinary event probabilities underflow in binary64, while their log ratio gives a usable conditional fidelity. The contraction needs at most four states per layer because the unresolved information consists of the current link check and the accumulated Bell error. This small width is a property of the circuit and ordering. The native engine has no repeater-specific rule. A specialized analytic recurrence is also efficient here. No exclusive capability or performance comparison with network simulators is claimed.

A [60-digit reference](repeater_precision.csv) uses the actual binary64 angles and independently propagates unnormalized even and odd error masses in mpmath. Across 448 vectors maximum absolute log-delivery error is 1.60 × 10⁻¹² and maximum absolute conditional fidelity error is 2.01 × 10⁻¹². For the regular 512-qubit case both are below 7.2 × 10⁻¹⁵. Full physical Qulacs checks through 16 qubits cover four vectors per regime and width, with maximum absolute event probability discrepancy 1.19 × 10⁻¹⁴. Wider cases use the recurrence. Native and WebAssembly tests enumerate masked patterns with overlapping readouts and shared physical flips, and exercise tiny probabilities, invalid requests and state/work limits. The API is opt-in and automatic dispatch is unchanged.

Use the [worker build](../reference/README.md#reproduce), the Qulacs environment and a Python interpreter with mpmath 1.3.0.

```sh
"$QPY" "$p/latent_repeater.py" "$d/worker" schedules
"$QPY" "$p/latent_repeater.py" "$d/worker" wide
"$QPY" "$p/repeater_precision.py" "$d/worker" "$MPPY"
```

[Equilibrium spin sampling](ISING.md) reuses the event calculation to draw full configurations and compute conditional bond means.
