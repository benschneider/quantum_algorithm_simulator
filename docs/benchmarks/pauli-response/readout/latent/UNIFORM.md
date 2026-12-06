# Separate uniform randomness from the part that needs simulation

5 December 2026 · experimental Quantsim core on a451a74 plus local changes · macOS arm64

Some measurements look random individually and carry useful information together. For example, two fair bits can have a parity with signed mean sin θ. One can sample their parity from the circuit, draw one independent fair bit, and reconstruct both measured bits. LinearParityPlan::with_uniform finds such directions automatically from the circuit and requested parities. The [original method](README.md) requires each requested parity to be deterministic in the Clifford circuit with rotations disabled. The new method retains that compiler for eligible residuals and uses the joint partition for other residuals. Both are opt-in.

## A structural symmetry at every angle

In the input frame let V be the binary span of the active rotation generators' X masks. Starting from zero, the state has support within V because each rotation is a combination of the identity and its Pauli generator. For any binary vector t orthogonal to V, the diagonal Pauli Z(t) fixes the state. Conjugating the commuting measured observables by Z(t) flips their signs according to the vector d whose entries are t·xᵢ for their respective X masks xᵢ. The joint distribution is unchanged by translating all outcomes by d. This holds at every parameter point, including tied angles and noncommuting rotations. Equivalently, a parity moment vanishes if the combined measured flip lies outside V. The argument uses the active frame after irrelevant gates are omitted. It describes a sufficient set of symmetries. Particular parameters and additional symmetries may yield more uniform bits.

Binary elimination on the wire rows of the combined flip matrix removes generator labels first. The remaining output-only rows span the translation space. In a reduced basis each translation has its own pivot bit. XOR these pivots out of the other outputs, giving invariant requested parities. Their distribution identifies a coset. Conditional on the coset, every outcome has equal probability, so the pivot bits are independent fair draws. Reconstruct the original outputs by XORing the corresponding translation masks into the sampled residual. An individual pivot can affect many physical bits. Physical readout flips are applied using the original output masks, preserving shared errors. Pure Clifford outputs are a special case with only a fixed offset and uniform translations. Related background includes [outcome codes for Clifford circuits](https://arxiv.org/abs/2304.05943).

## Sampling cost

The [benchmark](uniform_bench.csv) encodes independent noncommuting two-wire blocks and fair spectator bits with a dense CNOT circuit. It requests all physical bits. Each row gives medians over seven fresh processes, 65,536 shots, 1% independent physical flips and a 1 MiB lookup allowance. Total includes plan construction, preparation for one parameter vector and sampling to a packed buffer with a digest. It excludes startup and parsing. Peak RSS is the whole-process peak including the final diagnostic partition. Timings compare workload sizes within this method.

| Wires | Uniform bits | Computed moments | Build | Total | Peak RSS |
|---:|---:|---:|---:|---:|---:|
| 32 | 16 | 24 | 0.094 ms | 6.19 ms | 2.64 MiB |
| 64 | 32 | 48 | 0.177 ms | 11.79 ms | 3.05 MiB |
| 128 | 0 | 192 | 0.526 ms | 24.97 ms | 3.50 MiB |
| 128 | 64 | 96 | 0.370 ms | 23.96 ms | 3.55 MiB |
| 128 | 124 | 6 | 0.155 ms | 23.19 ms | 3.06 MiB |
| 128 | 128 | 0 | 0.126 ms | 23.12 ms | 3.08 MiB |

For 128 wires with 64 uniform directions the direct partition has one group and the original diagonal planner declines. The new plan uses 32 two-bit tables and 64 fair bits. At 124 uniform directions only two two-bit tables remain. The total cost changes little at this shot count because producing the full noisy output dominates. The all-uniform case is a control. Its direct partition already separates the outputs. The uniform count measures an exact translation symmetry, with no claim to measure the entire output entropy. For h directions, H(output) = h + H(coset) in bits.

## Verification and remaining boundary

The [mixed sweep](uniform_mixed.csv) contains 192 random circuits on 4, 8 and 12 wires with 24 Clifford gates, up to 12 interleaved Pauli rotations and six overlapping or empty parity requests. The original diagonal planner accepts six. The new planner accepts all 192, extracting at least one fair bit in 137. The joint fallback contributes to the coverage increase. Across eight parameter vectors, all 64 output probabilities agree with physical Qulacs within 8.89 × 10⁻¹⁶. Computed moments total 2,888. Small requests also fit a full joint table, so this comparison establishes coverage and correctness.

The [encoded sweep](uniform_check.csv) includes an additional H on one active wire per pair in the phase-sensitive variant. The new method plans 33/40 cases within 4,096 computed moments, compared with 6/40 for the strict diagonal method. All cases without the additional H fit. Seven phase-sensitive variants exceed the allowance, including 128 wires with 64 fair bits. The residual partition joins the encoded active bits. At 128 wires with 124 fair bits the phase-sensitive variant needs 15 moments for its four active outputs. This identifies a useful next test of recovering independent phase-sensitive groups in a different measurement basis. The verifier uses the withheld inverse encoding to check that the fair masks span exactly the spectator subspace and that every projected residual factor agrees with the logical Qulacs distributions across eight parameter vectors. Maximum discrepancy is 6.67 × 10⁻¹⁶. For accepted cases through 16 wires, two full physical Qulacs vectors verify every outcome within 6.25 × 10⁻¹⁷. Larger cases use the logical reference.

[Wide sampling checks](uniform_shots.csv) compare 352 physical, logical and cross-group parities for each of two noise rates and two sampling modes. All 1,408 comparisons at 65,536 shots fall within conservative Bernstein bands, with maximum absolute discrepancy 0.0156. The deterministic 128-wire case reproduces the strict sampler digest. Tests also cover shared noisy rows across 130 outputs, a signed Bell pair, an angle-dependent parity of two fair outputs, invalid inputs and moment limits. The existing design and its random stream are unchanged. The new method has its own draw order when it extracts fair bits.

The initial frame retains the combined limit of 511 requested rows and active rotations. Reduced parity requests can grow in weight and require another frame scan. The moment allowance counts computed nonconstant moments and excludes constant fair-bit tables. Residual groups can still require exponential work, and the usual individual response limits apply. This method samples final parity measurements from a zero input. It does not provide arbitrary amplitudes or intermediate measurements. Automatic dispatch is unchanged.

## Reproduce

Use the [worker build](../reference/README.md#reproduce), Qulacs 0.6.14, NumPy 2.4.6 and SciPy 1.17.1.

```sh
"$QPY" "$p/latent_uniform.py" "$d/worker" check
"$QPY" "$p/latent_uniform.py" "$d/worker" mixed
"$QPY" "$p/latent_uniform.py" "$d/worker" bench
"$QPY" "$p/latent_uniform_shots.py" "$d/worker"
```

The [phase-sensitive follow-up](PHASE.md) resolves the seven declines by changing the measurement basis. The numbers above describe the earlier residual compiler.
