# Which gate errors can imitate a measured signal?

5 December 2026 · experimental Quantsim core on a451a74 · simulated coherent faults

We tested the eight extra Hadamards in the [one-setting ladder](README.md). All eight can be imperfect without producing a mean signal at zero target offset, under arbitrary single-qubit unitary errors on those gates. The useful qualification is that the faulty gates can change the response to a real offset. Each upper edge can leak into its corresponding lower edge and vice versa. Every other first-order coupling between different edges is excluded by the circuit. Quantsim predicts those exclusions from the gate list before simulating any amplitudes.

## A rule for general circuits

In the ideal input Clifford frame, each Pauli generator has a binary mask of the bits it flips. Form the binary linear span V of the masks of all modeled nuisance rotations. With all target angles zero, the state after the ideal inverse has support only on V. This follows by expanding each nuisance rotation into its identity and Pauli terms. Pauli products flip the XOR of their masks, including when the generators anticommute. The span bounds the support for any values of the nuisance angles.

A measured X/Y parity with mask m connects an address b only to b XOR m. Its mean vanishes when m is outside V because the two addresses cannot both have amplitude. Differentiating in one target pulse at zero inserts its generator once, shifting the tangent support into x + V for its flip mask x. Thus the parity derivative vanishes unless m XOR x belongs to V. This reasoning applies to interleaved gates, finite nuisance angles and arbitrary fault locations in the modeled circuit. It needs no approximation in the nuisance angles. For tied target parameters, take the union over their pulses, including pulses whose ideal scores cancel. A surviving entry can still vanish by phase or cancellation.

RealReadout::with_nuisance takes the number of target slots and the total number of slots. It designs the original readout with nuisance omitted, then returns a class ID for every parity by binary elimination. Class zero is V. Equal IDs indicate possible first-order coupling. For faults during the inverse, include the ideal inverse and the modeled faults explicitly before the final measurement axes. The API requires the target circuit to pass the real readout criterion and uses the existing combined limit of 511 nonzero rotations. It reports structural exclusions, with no estimate of gain or noise strength. The support argument itself also holds for arbitrary fixed X/Y parities without the real readout criterion. Related [Pauli propagation work](https://www.nature.com/articles/s41534-024-00955-1) analyzes expectation paths in noisy variational circuits. We make no priority claim.

## Independent physical tests

[Qulacs sensitivities](sensitivity.csv) use all 18 physical wires. Insert an X, Y or Z rotation after each added H, testing all 24 faults individually at 0.1 rad. Then compose all three axes on each of the eight gates, using separate random unit directions at four scales. Such compositions can represent arbitrary single-qubit unitaries up to global phase. The nuisance masks together span eight dimensions. Each target parity retains a bit on an untouched rung, so all 16 belong to nonzero classes. Their eight classes coincide in pairs across the rails. This reduces the possible first-order response from 256 entries to 32, including the 16 gains. It does not require the two errors on a wire to match.

We computed all score means and every entry of the response matrix with state vectors. With one target active its pulses compose to a single rotation, so its state at π gives twice the exact tangent at zero. The largest forbidden mean and derivative magnitudes over the test cases were 3.11 × 10⁻¹⁵ and 7.56 × 10⁻¹⁶. For the combined 0.1 rad case, a permitted cross response reached 0.0921. A positive control inserts a correlated X₀Z₁ fault that imitates the first target. Quantsim places that target in class zero, and its observed mean is sin(0.1) ≈ 0.09983 at zero true offset. A separate Rust regression shows how two faults can jointly create a false signal even when neither can alone.

[Finite offsets](finite.csv) use 64 independent signed target vectors of 16 angles with magnitudes uniform on [0.03, 0.09] rad. Every vector gets independent random directions on each of the eight faulty gates, held fixed across scales. Each scale is the Euclidean norm of the three sequential X, Y, Z rotation angles per gate. The table uses exact expected scores without shot noise or readout flips. The increment is the difference from the ideal gate score for the same target vector. RMS is pooled over 1,024 components. The total includes the first-order estimator's intrinsic nonlinear bias.

| Fault scale per gate (rad) | RMS change (rad) | Total RMS error (rad) | Wrong expected signs / 1,024 |
|---:|---:|---:|---:|
| 0 | 0 | 0.000339 | 0 |
| 0.01 | 0.000363 | 0.000489 | 0 |
| 0.10 | 0.003625 | 0.003642 | 0 |
| 0.30 | 0.010901 | 0.010934 | 1 |
| 1.00 | 0.036980 | 0.037079 | 113 |

The small-error change is roughly linear in the fault scale for this distribution. More shots cannot remove this systematic shift. The results leave hardware error rates, leakage, nonunitary faults and general correlated errors open. The class guarantee covers the zero-target mean and its first derivatives. Higher-order target terms can couple different edges. A practical next experiment is to estimate the eight allowed two-by-two response blocks using simultaneous known test offsets and see how much bias a correction removes when the faulty gates remain stable.

## Mixed circuits and reproduction

[Mixed checks](nuisance_mixed.csv) use 96 fresh four-pulse circuits on 4, 6, and 9 wires with interleaved Cliffords. The ideal reference search succeeded on 92. Each gets 1, 3 and 6 random Pauli faults at arbitrary positions, with angles uniform on [−2, 2] rad. Dense state tangents checked 856 excluded means and 2,556 excluded derivatives across 276 cases. All were below 2 × 10⁻¹⁶. The same tests contained 99 means and 151 cross responses above 10⁻⁸ in permitted entries. These checks exercise a sufficient structural rule and do not estimate hardware prevalence.

Use the worker and design JSON from the [reference reproduction commands](README.md#reproduce).

```sh
"$QPY" "$p/reference_faults.py" "$d/worker" "$d/design.json" sensitivity
"$QPY" "$p/reference_faults.py" "$d/worker" "$d/design.json" finite
"$PY" "$p/nuisance_mixed.py" "$d/worker"
```

The [simultaneous calibration experiment](BATCHES.md) uses these classes to schedule finite probes and measures correction quality under drift.
