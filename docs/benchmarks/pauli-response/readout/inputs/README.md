# Which control caused the error?

5 December 2026 · experimental Quantsim core on a451a74 · simulated experiments

The [previous ladder experiment](../README.md) measured the signs of eight offsets on one rail of a Bell-pair ladder. What if the opposite rail also has errors? For a maximally entangled pair, an operation on one side has exactly the same effect as its transpose on the other. The ambiguity survives every endpoint measurement of the same prepared state. **Change the input so that one source reverses its response and the other keeps its sign.** Adding and subtracting the two signals separates the sources.

## Same shot budget, different information

The 18-wire ladder now has eight offsets on each rail. Adjacent XⱼZⱼ₊₁ generators anticommute. Each rail receives 28 pulses. The lower rail reverses the upper rail's pulse order, realizing the transpose for equal angles because each pulse matrix is symmetric. The [Rust compiler](../../../../../crates/quantsim_core/src/core/pauli_response/readout/inputs.rs) found two preparations. The first starts in zero. The second flips the first eight upper input bits before Bell preparation. Both retain the same X/Y measurement axes and two-bit parities. The inverse input flips at the endpoint can be applied by classically reversing the corresponding Y outcomes. No extra entangling gates are needed.

At zero the original setting measures eight signed sums of the two rails' offsets. The second measures their differences up to known signs. The averaged ideal Fisher matrix for all 16 offsets is the identity. Each preparation alone has rank eight. Two settings are minimal for these computational inputs and this local identification task. The [distribution check](check.csv) compares a top-only error to a bottom-only error of the same size. Their total variation distance is below 4.5 × 10⁻¹⁷ in the first setting and 0.144 in the second. The exact equality in the first setting follows from the Bell transpose identity.

| Lower-rail offsets | All eight upper signs correct, original | All eight upper signs correct, two inputs | Upper RMS error, original → two inputs | All 16 signs correct, two inputs |
|---|---:|---:|---:|---:|
| Zero | 498/512 | 502/512 | 0.0155 → 0.0158 rad | — |
| Independent | 49/512 | 495/512 | 0.0619 → 0.0156 rad | 483/512 |
| Opposed, 1.5 times as large | 0/512 | 493/512 | 0.0924 → 0.0159 rad | 492/512 |

The [shot study](blind.csv) uses 4,096 total shots per run in this table, with 1% independent flips on each measured physical bit. The two-input design gets 2,048 shots at each input. Both designs share the first 2,048 shots. The original estimator assumes the lower offsets are absent and uses the upper scores. The two-input estimator averages the scores for each source with the preparation label attached. It uses no calibration of the readout noise. Upper offsets cover all 256 sign vectors twice with independently drawn magnitudes from 0.03 to 0.09 rad. The independent lower offsets use the same distribution with an independent shuffle. The clean row is a control for the cost of splitting the shots. At 16,384 shots the independent case gives all 16 signs in 512/512 runs with two inputs, while the original gets all upper signs in 47/512. The latter estimates the wrong combination increasingly precisely. Perfect recovery in this finite study is specific to the tested offsets and noise.

## A failure that a good fit would hide

A 19th wire controls an additional rotation XⱼZⱼ₊₁Z₁₈ alongside each upper pulse. When wire 18 stays in zero, the extra term is exactly another upper rotation. The two rotations commute and their angles add. Even at finite angles there is no discrepancy in the likelihood that would reveal the missing source. The compiler can account for the coupling once it appears in the candidate model. It then includes the spectator among the input flips and generates four settings for the 24 offsets. This separates the three sources sharing each parity.

| Candidate model | Prepared inputs | All upper signs correct | Upper RMS error | All 24 signs correct |
|---|---:|---:|---:|---:|
| Two rails | 2 | 53/512 | 0.0615 rad | — |
| Two rails and spectator coupling | 4 | 498/512 | 0.0157 rad | 470/512 |

The [spectator experiment](spectator.csv) uses the same 512 sets of 24 independent offsets for both designs, with 4,096 total shots and 1% readout flips. The four-setting design uses 1,024 shots per setting. This is a controlled model mismatch. The compiler separates the supplied generator hypotheses. It cannot discover an omitted error that has exactly the same response as a supplied one under every selected preparation. Identical full Pauli labels up to sign remain indistinguishable to first order for any computational input. Device drift, errors in the preparation flips and asymmetric readout are outside this study.

## The general rule

Write each generator in the input Clifford frame as iᵖXˣZᶻ. At zero the measurement score includes a signed parity (−1)^(x·y) of the outcome y. A computational preparation b and its inverse around the ideal-frame circuit multiply that contribution by (−1)^(z·b). The same real-basis certificate applies because the generator phase changes by an even power of i. In each trial the score therefore contains the character (−1)^(x·y + z·b). At zero the outcome is uniform. Distinct x masks are already orthogonal. When x is the same, uniform b over a subspace separates two labels exactly when some vector in the subspace has odd overlap with their z difference. The sum of the cross terms then vanishes. This proves orthogonality for all distinct labels at zero. Tied parameter scores add and can cancel. At finite angles each certified measurement still attains the Fisher matrix for its chosen input at regular points. The diagonal Gram guarantee is local to zero.

The compiler groups equal flip masks and compares each label with its group anchor. It reduces the attainable sign changes to a basis of physical input flips, tracking their wire combinations. Each distinct pair within a group has a last differing basis bit. At that bit the algorithm assigns a binary increment avoiding the XOR of the pair's earlier codes. Later bits affect both labels equally, so their codes remain distinct. With k pairs ending at a bit, at most k increments are forbidden. Taking the first available increment gives a finite schedule of uniform binary combinations. The schedule stores its generators compactly and materializes one preparation on request. It does not enumerate inputs over the full register. All-zero input is always the first setting.

An [exhaustive control](general.csv) uses one, three or eight groups of two, three, four, five or eight distinct labels, with five marker wires. It tests 120 seeded sets. Every design produces an identity Gram within each group. The compiler matched the minimum among all 374 binary subspaces of the five marker wires in 114 cases. Six used twice the minimum number of settings. This comparison concerns uniform linear schedules with orthogonal scores. Unequal allocations, other prepared states or weaker identifiability requirements can have different optima. The reported build times are individual samples. Rust regressions include 140 labels spanning multiple words, an odd dependency requiring four preparations, repeated labels, tied signed scales and a nontrivial Clifford endpoint.

## Independent check and replay

The shot generator evolves eight virtual bits. After Bell unpreparation an edge j flips lower j and upper j+1. Its upper generator reads the previous virtual bit through Z and its lower generator reads the next. A preparation flip adds the appropriate sign. This gives an independent dense evolution on 256 amplitudes. The original 18-wire Quantsim circuit computes all 256 parity moments and their 16 derivatives. Across five angle vectors and both preparations, every joint probability agrees with the independent model within 2.78 × 10⁻¹⁷, every probability derivative within 4.17 × 10⁻¹⁷ and every Fisher matrix entry within 3.45 × 10⁻¹⁵. The noisy shots come from the independent dense model with parity flip probability 2e(1−e). This models two disjoint physical readout bits per parity. Only the estimator uses the compiled score rows.

Use the [parent prerequisites](../README.md) and run from the parent directory.

```sh
python build.py /tmp/readout
for task in check blind general spectator; do
  python inputs.py /tmp/readout/worker "$task" > "/tmp/$task.csv"
done
python ../../maxcut/check_wasm.py real_readout
```

The next question is whether a different stabilizer preparation can separate the sources in one setting while keeping the ladder entangled. Rotating the reference half changes which lower-rail generators have the same action as upper-rail generators. Compare that change with the two-input schedule at equal shots and report any additional gates and parity weight.
