# Independent measured signals inside a connected circuit

5 December 2026 · experimental Quantsim core on a451a74 · macOS arm64

Two signals can depend on many of the same physical wires and still have an independent joint distribution. We encoded independent two-qubit systems with a random invertible binary transformation. The simulator receives long Pauli rotations and overlapping measured parities, with all physical wires in one connected component. It receives no description of the encoding. Quantsim identifies the pairs, builds a four-outcome table for each, and represents the full distribution as their product. A true coupling between the first two pairs merges just those pairs. This is a statement about the specified measurement distribution for fixed parameters on the zero input. It leaves the physical state and other observables unrestricted.

| Qubits | Extra coupling | Independent groups | Largest group | Nonconstant moments | Build | Evaluate per vector |
|---:|---|---:|---:|---:|---:|---:|
| 8 | none | 4 | 2 | 12 | 0.066 ms | 1.72 µs |
| 18 | none | 9 | 2 | 27 | 0.119 ms | 3.22 µs |
| 64 | none | 32 | 2 | 96 | 2.42 ms | 15.39 µs |
| 128 | none | 64 | 2 | 192 | 17.21 ms | 40.80 µs |
| 128 | one | 63 | 4 | 201 | 18.17 ms | 43.83 µs |

At 128 qubits, the 64 tables contain 256 probabilities in total, representing a distribution on 2¹²⁸ possible readings. This count describes the returned probability payload. The compiled plans and the gate list use additional memory. Expanding all outcomes still takes exponential space. Timings are medians of seven fresh processes, each querying 64 parameter vectors. Build includes partitioning and compiling the individual moments. Evaluation includes all factor probabilities, excluding output formatting and parsing. Setup is the larger cost at wide sizes. The experiment compares representations and verifies correctness, with no speed ranking against other engines.

## Why the rule works

Move each Pauli rotation and each requested output Z parity into the input Clifford frame. A backward scan drops rotations that commute with every relevant later label. Such a rotation commutes with every product that can appear in a measured moment. Retained operators have both a Pauli commutation relation and a bit-flip mask in this frame. We form components by joining anticommuting labels, then joining labels occurring together in a basis of binary dependencies among flip masks. Elimination records the original labels used to cancel each dependent row. These fundamental dependencies span the kernel. Consequently any subset whose combined XOR is zero has zero XOR separately in each component. Pairwise tests alone miss a relation such as x₃ = x₁ XOR x₂.

Here is a direct factorization argument. Operators in different components commute, so any measured moment evolves as a product of within-component Heisenberg observables. Expand each observable in Pauli products. A term in the full product has nonzero expectation on the all-zero input only if its flips cancel. The dependency rule requires cancellation separately within every component. Each surviving component term is diagonal, and its eigenvalue on zero multiplies with the others. Thus every joint parity moment factors. The binary Walsh transform gives the product of the group distributions. There is no small-angle assumption. Tied slots work for each fixed value. Averaging over a shared random parameter may induce correlations. This is a sufficient partition and can miss other factorizations. The approach uses established [Pauli propagation](https://www.nature.com/articles/s41534-024-00955-1) and binary linear algebra. We make no priority claim.

Independent physical bit flips at a nontrivial rate can correlate measured parities that share a wire. The planner merges such groups and attenuates each product moment according to the weight of its physical XOR mask. It treats rates zero and one as deterministic. The [seeded sampler](SAMPLING.md) draws the ideal factors first and applies each physical error once to every affected reading. It preserves the small ideal tables for sampling even when noisy probability tables merge.

## Checks and scope

[Encoded cases](check.csv) use five independent rotations per logical pair (X on each wire, XX, Z on the first and another X on the first). The optional bridge is an XX rotation on logical wires 1 and 2. An encoding E comprising 10n random CNOTs preserves the all-zero state. We conjugate each generator and output observable by E and supply the resulting strings directly. The physical gate graph is connected in every case. At widths 8, 12 and 18, Qulacs independently evolves the encoded physical circuit and checks every joint outcome at four parameter vectors, with maximum discrepancy below 4 × 10⁻¹⁷. At every width through 128 it also checks all local tables using the original two- or four-qubit logical problem at all 64 points, with maximum discrepancy below 9 × 10⁻¹⁶. There is no 128-qubit state-vector check. These fixtures have deliberately planted structure.

[Mixed cases](mixed.csv) contain 96 circuits on 4, 8 and 12 wires, six random output parities and up to eight interleaved Pauli rotations. The planner splits 58 ideal distributions and 30 distributions with 1% readout flips. Total nonconstant moments are 3,452 and 4,830 respectively, compared with 6,048 for 96 unfactored six-bit distributions. Every outcome at four parameter points for both noise rates agrees with full Qulacs probabilities within 1.23 × 10⁻¹⁵. The [original calibration settings](ladder.csv) each split into four pairs, reducing 255 nonconstant moments to 12. All joint noisy outcomes agree within 2.34 × 10⁻¹⁵. The Rust tests include a three-bit XOR constraint with pairwise independence, an anticommuting bridge, deterministic rows, multiword masks, inactive gates, shared parameter slots and readout-induced dependence.

ParityPartition::new returns groups of row indices and a moment count without building the tables. JointParityPlan::new takes a maximum total nonconstant moment count and compiles a ResponsePlan for each. The count is a work guard, with no aggregate byte bound. The partition permits 511 measured rows and relevant rotations combined, plus the usual frame limits. A large inseparable group may be declined before enumeration. probabilities() returns the factor tables in group order, with the first row in each group as the least significant bit. Raw floating-point roundoff may produce small negative entries. The opt-in API has no effect on automatic simulation or seeded samples.

## Reproduce

Use the worker and design JSON from the [reference setup](../reference/README.md#reproduce). QPY uses Qulacs 0.6.14 and NumPy 2.4.6.

```sh
"$QPY" "$p/joint.py" "$d/worker" check
"$QPY" "$p/joint.py" "$d/worker" mixed
"$QPY" "$p/joint_ladder.py" "$d/worker" "$d/design.json"
```

[Sharing the input Clifford frame](BUILD.md) removes repeated scans during table construction and preserves the seeded shots.

[Recovering independent contributions from physical outputs](../latent/README.md) removes the need to request the decoded logical parities on a deterministic Clifford reference.
