# Change the reference to separate control errors in one setting

5 December 2026 · experimental Quantsim core on a451a74 · simulations on macOS arm64

An error on either half of a Bell pair can leave the same signal. Our [previous experiment](../inputs/README.md) separated the two sources by alternating between two preparations. Here Quantsim changes the orientation of four qubits in the prepared state. Both rails remain maximally entangled with each other. Each of the 16 offsets now has its own two-bit signal in the same experiment. A setting is a circuit configuration that can be repeated for many shots.

| Design | Settings | Independent signals near zero | All 16 signs correct, ideal | All 16 correct, 1% flips | RMS error, 1% flips |
|---|---:|---:|---:|---:|---:|
| Original Bell reference with compiled readout | 1 | 8 | 0 / 512 | 0 / 512 | 0.06139 rad |
| Alternate computational inputs | 2 | 16 | 486 / 512 | 478 / 512 | 0.01600 rad |
| Rotate four lower wires | 1 | 16 | 500 / 512 | 490 / 512 | 0.01574 rad |

[Shot data](shots.csv) use the same 512 hidden vectors for all three methods, with independent signs and uniform magnitudes from 0.03 to 0.09 rad. Qulacs 0.6.14 evolves all 18 physical qubits, NumPy samples full bit strings, and each measured bit independently flips with probability 0 or 1%. All methods use 4,096 total shots per vector. The two-input design uses 2,048 per setting. Estimates are raw averages of signed parity scores, with no fitting or noise correction. The original score estimates combinations shared by both rails and is included as a diagnostic. Its RMS error treats these as estimates of the individual offsets. Both improved designs have the identity Fisher matrix per ideal shot at zero. We draw no conclusion of better statistical efficiency from the difference between 478 and 490.

## How the design works

For each Pauli rotation, propagate its generator back through the preceding ideal Clifford gates. Its X mask specifies which bits it flips in the input frame. Under the [real readout criterion](../README.md) that mask becomes a measured parity with a signed coefficient. At zero the outcomes are uniform, so different masks give orthogonal signals. Two distinct generators can have the same mask. A local Hadamard before the first pulse exchanges X and Z on that wire, potentially changing which bits flip. Local unitaries preserve all the Schmidt spectra of the prepared state.

ReferenceDesign::search takes a gate list, allowed wires and trial limit. It counts distinct input-frame Pauli labels up to sign. Inserting a Clifford before all pulses conjugates these labels by a common Clifford, preserving their count even with interleaved gates. The search tests subsets by cardinality and accepts a real readout with as many distinct masks as labels. This certifies separation of distinct labels. Repeated generators and tied coefficients can still give dependent parameter signals. The actual rank at zero is the rank of the score coefficients. Apply the returned circuit followed by readout().basis_change(). The search is opt-in, scales exponentially in allowed wires in the worst case, and distinguishes budget exhaustion from exhaustive failure. It minimizes the number of changed wires within this family and certificate. It has no objective for hardware depth or gate noise.

On the two rails, every adjacent edge needs at least one changed lower endpoint to separate it from its upper counterpart. Four disjoint edges give a lower bound of four sites. The alternating sites 10, 12, 14, 16 (zero-based) cover all eight edges. The generic search found these after 207 trials, with median time 1.27 ms over 21 fresh processes excluding parsing and startup. The circuit adds four H gates before the pulses and four in the inverse. All configurations use 18 CNOTs plus the same 56 modeled Pauli rotations. Counting the rotations as primitives, the gate counts including readout are 118 for the original and 126 for the rotated setting. The second computational input uses 134 before optimizing its output relabeling. These counts exclude any hardware decomposition.

[Independent score checks](check.csv) compare all 16 predicted log-probability derivatives against Qulacs at every one of the 262,144 outcomes in each configuration. Activating one slot alone composes its pulses into one unit-scale rotation. Its state at π equals twice its state derivative at zero. Dividing by the uniform zero-angle amplitude therefore checks the score including its sign. Maximum discrepancy was 2.23 × 10⁻¹⁶ or smaller.

## Beyond the ladder

[Mixed circuits](mixed.csv) contain interleaved Clifford gates and 3, 6 or 10 random Pauli strings with independent slots. Each width and pulse count uses seeds 35200–35215. All wires are permitted. The table counts circuits for which the compiler certifies a single setting with full parameter rank at zero.

| Wires | Circuits | Fixed reference | Reference search | Search found no certificate |
|---:|---:|---:|---:|---:|
| 4 | 48 | 8 | 21 | 22 |
| 6 | 48 | 18 | 37 | 10 |
| 9 | 48 | 19 | 43 | 3 |
| Total | 144 | 45 | 101 | 35 |

Eight additional returned designs have repeated labels and deficient parameter rank. For all 109 returned settings, an independent dense tangent simulation checked the score at zero and the full classical versus quantum Fisher matrices at zero and one finite angle vector. Maximum absolute discrepancies were 4.45 × 10⁻¹⁶ and 8.22 × 10⁻¹⁵ respectively. A missing certificate leaves other preparations and measurements open. These circuits are a reproducible test distribution, with no claim about prevalence on hardware.

The result assumes a known generator model, a controllable insertion boundary and ideal preparation and inverse gates. Readout flips are the only simulated noise. The first-order estimates are local, and larger angles can introduce bias or ambiguities. The [follow-up on imperfect reference gates](FAULTS.md) tests systematic errors in all eight added gates and derives a general rule for which signals they can affect. [Real quantum statistical models](https://quantum-journal.org/papers/q-2022-03-10-665/) and [generator-based probe design](https://journals.aps.org/pra/abstract/10.1103/9j68-98b2) have prior literature. This experiment demonstrates a circuit compiler and establishes no priority claim.

## Reproduce

Run from the repository root. PY selects the existing benchmark environment, and QPY selects Python with Qulacs 0.6.14 and NumPy 2.4.6. The two environments may coincide.

```sh
p=docs/benchmarks/pauli-response/readout
d=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
"$PY" "$p/build.py" "$d"
"$PY" "$p/reference_design.py" "$d/worker" > "$d/design.json"
"$QPY" "$p/reference_shots.py" "$d/design.json" check
"$QPY" "$p/reference_shots.py" "$d/design.json" 512
"$PY" "$p/reference_mixed.py" "$d/worker"
```
