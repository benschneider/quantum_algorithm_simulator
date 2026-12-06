# What a successful Bell-pair purification can reveal about correlated errors

5 December 2026 · four-qubit application pilot using the [joint output table](OUTPUT.md)

Two noisy Bell pairs enter a bilateral CNOT parity check. Keep the first pair when the second pair's measured bits agree. This is a simple recurrence step related to [entanglement purification](https://doi.org/10.1103/PhysRevLett.76.722). Suppose one half of each input pair experiences an X rotation of magnitude θ with a random sign. Each sign is equally likely to be positive or negative. Compare shared, independent and opposite signs between the two pairs. Each individual input density matrix is identical across the three models. The correlated ensembles have different joint inputs.

| Rotation signs at θ = 0.8 rad | Input fidelity | Success probability | Accepted fidelity | Accepted X mean on one half |
|---|---:|---:|---:|---:|
| Shared | 0.848353 | 0.742700 | 0.969036 | −0.346438 |
| Independent | 0.848353 | 0.742700 | 0.969036 | 0 |
| Opposite | 0.848353 | 0.742700 | 0.969036 | +0.346438 |

The acceptance and Bell fidelity conceal the sign correlation. A local X measurement on the retained pair reveals it. For p = sin²(θ/2) and signs s,t, the unnormalized retained state is (1−p)|Φ⁺⟩ − st p|Ψ⁺⟩. The discarded pair is in the same Bell state for both accepted branches. Thus acceptance is A = (1−p)²+p², fidelity is (1−p)²/A, and the conditional local X mean is −2p(1−p)E[st]/A. The observed mean distinguishes the three specified models. Other error mechanisms may produce the same mean. The local bias establishes a difference in the retained states. Its effect on a subsequent protocol depends on the operations performed there.

For each sign realization, compile the joint distribution of the acceptance parity and one output observable. Average the unnormalized tables over signs before conditioning. The Bell fidelity is (1+⟨XX⟩−⟨YY⟩+⟨ZZ⟩)/4 on accepted pairs. A fourth setting measures X on one half. The [sweep](purification.csv) covers six angles and three sign correlations. All joint probabilities agree with full Qulacs, and conditional results with the formulas above, within 1.12 × 10⁻¹⁵. No shot sampling is needed. This is a four-qubit correctness demonstration with perfect gates and readout apart from the prescribed input rotations. It establishes neither scale nor a unique capability. [ReQuSim](https://doi.org/10.1103/PRXQuantum.5.010351) already models repeater protocols. A possible use for Quantsim is supplying conditional gate-level statistics for a larger protocol model. A useful next test is whether the hidden correlation changes a later purification step or an application observable under a realistic drift process.

Use the [worker build](../reference/README.md#reproduce) and Qulacs environment.

```sh
"$QPY" "$p/latent_purification.py" "$d/worker"
```

The [two-link schedule comparison and wide chain](REPEATER.md) test which correlations affect delivered fidelity and evaluate rare success events directly.
