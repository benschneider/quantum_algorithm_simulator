# Discover independent signals from physical output requests

5 December 2026 · experimental Quantsim core on a451a74 · macOS arm64

In the [earlier encoded benchmark](../joint/README.md) the caller requested specific logical parities. Here the caller requests each physical bit, with no decoder or logical pair labels. The physical circuit is connected, and the physical readings are correlated. Quantsim finds independent contributions inside the circuit and learns how to combine them by XOR to produce the requested outputs. On the 128-wire fixture the direct parity partition has a single group. The new plan finds 64 hidden two-bit groups. Adding one true interaction between two groups produces a four-bit group and 62 pairs. The implementation uses no recognition of pairs, bridges or the encoding.

## Physical sampling

[Measurements](bench.csv) are medians over seven fresh processes per case. Each uses 65,536 shots and an optional lookup allowance of 1 MiB. The table gives the 1% independent physical readout flip cases. Total includes building the plan, preparing the lookup for one parameter vector and drawing shots into a reused packed buffer with a digest. It excludes process startup, parsing and output formatting. Peak RSS is the median whole-process peak from wait4, including a final diagnostic partition check. The 128-wire runs use 200 KiB of lookup payload.

| Physical wires | Extra coupling | Direct groups | Hidden factors | Largest factor | Moments | Build | Total | Peak RSS |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 32 | none | 1 | 16 | 2 bits | 48 | 0.111 ms | 6.38 ms | 2.72 MiB |
| 64 | none | 1 | 32 | 2 bits | 96 | 0.252 ms | 13.16 ms | 3.09 MiB |
| 128 | none | 1 | 64 | 2 bits | 192 | 0.656 ms | 26.87 ms | 3.94 MiB |
| 128 | one | 1 | 63 | 4 bits | 201 | 0.753 ms | 27.11 ms | 4.08 MiB |

The direct table method would require 2¹²⁸−1 nonconstant moments for its single group and declines within the budget. The new method samples the physical output with 192 moments and a binary map. This is a tractability difference for these two Quantsim representations. The circuits have deliberately planted structure. We make no claim of a speed record or exclusivity. Other simulators can exploit structure too. No state vector is exported.

## Why the hidden factors suffice

Consider a zero input and the circuit with its rotations turned off. The current method requires each requested parity to be deterministic in this Clifford circuit. In the input frame its observable is a signed diagonal Pauli. Separate its sign, which gives one bit of the fixed output offset. Group the active rotation generators using anticommutation and binary dependencies of their flip masks, as in the [joint partition](../joint/README.md). At this stage the measured labels do not join groups. The resulting generator groups commute across groups and their flip spans form a direct sum.

For any product D of the unsigned diagonal observables, D fixes the zero input. Conjugation by D preserves every rotation generator up to sign. Write U as the product of the commuting group unitaries Uᵍ. The moment on zero is the expectation of U†DUD, which is the product of operators Uᵍ†(DUᵍD) from the individual group algebras. Expand each in Pauli products. A term has zero net flip only when each group has zero net flip, by the direct sum. Surviving diagonal terms have multiplicative eigenvalues on zero. This factors the moment into the product of the moments from the separate groups. Multiplication of binary Fourier transforms corresponds to XOR convolution of the distributions. Thus each group can draw a random vector independently, with all vectors XORed into the fixed offset. The physical output bits themselves can be strongly correlated. The argument concerns measured probabilities and does not require the quantum state to be a product across physical wires.

For one group, each output is a binary linear functional on the group's possible flips. Its signature is the list of commutation signs with the group's generators. Binary elimination chooses independent output signatures and expresses every other reading in that basis. Only 2ʳ−1 moments are needed for a group of signature rank r. Each moment uses the [shared input frame](../joint/BUILD.md) with rotations restricted to that group. The existing sampler applies the resulting output masks and optional physical readout errors. This design can compress a single large group with few independent measured signatures. The total number of latent bits may exceed the number of requested outputs. Several latent outcomes can then contribute to the same observed string, so point probability queries may require summation. The sampler avoids that summation.

## Independent evidence and limits

The [encoded fixtures](check.csv) use five rotations per logical pair, including noncommuting X and Z rotations, optionally adding an XX bridge. A random CNOT encoding is applied to their generators. Only the resulting long Pauli strings and individual physical bit requests reach the worker. For each inferred factor, the verifier uses the withheld decoding map to identify the contributing logical bits and checks a bijection with the expected logical block. It compares every table entry with a small logical Qulacs state at 32 parameter points through 128 wires, with maximum error 6.67 × 10⁻¹⁶. Full physical Qulacs states independently check every outcome at four points through 18 wires, with maximum discrepancy 1.12 × 10⁻¹⁶. The larger cases use the logical reference only.

[Mixed tests](mixed.csv) use 96 circuits on 4, 8 and 12 wires with interleaved Clifford gates and tied random Pauli rotations. Appending the inverse Clifford circuit and a fixed bit shift makes the reference deterministic. Six random requested parities can overlap or be dependent. All 64 outcomes at eight parameter points agree with physical Qulacs within 2.11 × 10⁻¹⁵. The planner finds multiple factors in 45 cases. The total number of moments is 1,182 compared with 6,048 for unfactored six-bit tables. This is a constrained distribution of mixed circuits.

[Wide shots](shots.csv) check 128 single physical bits, 128 withheld logical parities, 64 logical pair parities and 64 distant physical pairs. Independent logical Qulacs circuits predict the signed means, including attenuation by the physical parity weight. All 384 checks pass for each of four combinations of noise (0 or 1%) and sampling (scalar or lookup), with maximum discrepancy 0.0162 at 65,536 shots and maximum fraction of the conservative Bernstein band 0.637. Both pre-existing sampler modes reproduce their saved 90-case checks, including seeded digests, byte for byte. The new sampler has its own draw order.

LinearParityPlan::design returns the packed offset, basis masks and local tables via accessors. Its sampler produces the originally requested bits. A random requested parity under the angle-free Clifford circuit yields Ok(None). Invalid inputs and planning limits give errors. The combined limit is 511 active rotations and requested rows, with a caller-supplied aggregate moment limit and the usual individual contraction limits. The largest local signature rank still determines an exponential cost. These conditions can fail even on Clifford circuits, for which other backends are available. General [commuting circuit sampling](https://arxiv.org/abs/1005.1407) also has hardness results. The factorization is an exact sufficient criterion within a restricted family. Automatic dispatch is unchanged.

## Reproduce

Use the worker from the [reference setup](../reference/README.md#reproduce). QPY uses Qulacs 0.6.14 and NumPy 2.4.6.

```sh
"$QPY" "$p/latent.py" "$d/worker" check
"$QPY" "$p/latent.py" "$d/worker" mixed
"$QPY" "$p/latent.py" "$d/worker" bench
"$QPY" "$p/latent_shots.py" "$d/worker"
```

The [distribution comparison experiment](DIAGNOSIS.md) uses two such plans to find a physical parity that reveals a hidden change.

The [uniform translation method](UNIFORM.md) extends the sampler to random Clifford outputs and retains angle-dependent correlations.

The [Taguchi design](taguchi/README.md) screens combinations of fit controls and noisy angle calibration settings, then confirms the predictions on fresh seeds.
