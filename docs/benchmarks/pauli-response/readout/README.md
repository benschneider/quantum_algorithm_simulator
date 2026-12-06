# Design one measurement that reveals eight hidden error signs

5 December 2026 · experimental Quantsim core on a451a74 · simulated circuits and shots · macOS arm64

In a calibration experiment, a control can turn slightly too far in either direction. The usual measurement of our 18-qubit test circuit gives exactly the same distribution for **all 256 ways to assign signs to eight offsets** at fixed magnitudes. Repeating that measurement cannot determine which way to adjust a control. Quantsim reads the circuit and designs a different setting. Every shot now carries eight signals, each obtained by comparing two measured bits. The same setting works for all the offsets. A setting means one circuit configuration repeated for many shots.

[Closing the loop](feedback/README.md) applies one correction from 4,096 shots and evaluates the original circuit on fresh shots, including weak and zero-offset controls.

## A shot experiment

The ladder has nine Bell pairs on its rungs. The upper rail experiences 28 rotations about neighboring XⱼZⱼ₊₁ axes, followed by the inverse Bell preparation. Adjacent generators anticommute. Each edge has an independent total offset distributed equally over its occurrences. There are 64 gates counting each Pauli rotation as one gate. The generated measurement uses Y on eight wires and X on the others, with zero additional entangling gates. The eight scores at zero are signed two-bit parities. Their covariance is the identity. The mean score is a first-order estimate of the signed angles in radians.

| Shots per experiment | Individual signs correct | All eight signs correct | RMS angle error |
|---:|---:|---:|---:|
| 1,024 | 3,854 / 4,096 | 308 / 512 | 0.03160 rad |
| 4,096 | 4,081 / 4,096 | 497 / 512 | 0.01585 rad |
| 16,384 | 4,096 / 4,096 | 512 / 512 | 0.00801 rad |

Each reported experiment has a 1% independent probability of flipping each physical readout bit. In the [varying-offset test](blind.csv), all 256 sign patterns occur twice in shuffled order with independently drawn magnitudes uniform from 0.03 to 0.09 rad. The estimator uses the compiled score and the shots alone, with no knowledge of the chosen offsets or noise rate. The simulator computes all joint parity probabilities from 256 Walsh moments and samples the joint counts with a multinomial draw. The eight estimates share the same shots. The [fixed-offset test](noise.csv) measures repeated experiments at one vector and several flip rates. It recovered all eight signs in 508 of 512 runs at 1% and 4,096 shots. The varying-offset experiment includes smaller angles and is the main result. Perfect recovery in a finite trial gives no guarantee of zero error. Small angles approaching zero need more shots to resolve their sign.

The computational readout ambiguity follows because the edge flip masks in the input frame are independent. A branch with a given output bit string has a definite parity of selections for each edge. Reversing a parameter's sign changes each amplitude by an overall sign specific to that bit string. Squaring the modulus erases it. We checked the invariance for the 256 sign patterns with an independent expansion in ordered edge products. The new basis lets these amplitudes interfere. The ideal Fisher matrix in this basis has rank eight at zero. Local sensitivity and global uniqueness are separate properties.

## What the compiler certifies

The [opt-in Rust API](../../../../crates/quantsim_core/src/core/pauli_response/readout.rs) accepts a zero-state preparation and a sequence of Clifford gates and Pauli rotations. Each angle is a scaled parameter. It returns the inverse of the ideal Clifford circuit with adjacent inverse gates canceled, a set of wires to measure in Y after that inverse, and the parities to score. All remaining wires are measured in X. A literal mirror needs no extra inverse. In other circuits undoing the ideal Clifford can be costly. The result includes an iterator for the actual gates to append before computational measurement. It also gives a sparse factorization of the Fisher matrix at zero and the corresponding score for a packed shot. No state vector is constructed during design.

Write the input-frame generator of pulse j as Pⱼ = iᵖʲ Xˣʲ Zᶻʲ after conjugation by the preceding ideal Clifford gates. Solve **xⱼ · v = 1 + pⱼ (mod 2)** for every generator with nonzero scale. If D applies S† on the wires selected by v, the phase parity of DPⱼD† is odd. Thus −iDPⱼD† is real. Exponentiating each real generator gives a real matrix at every angle, even when generators do not commute. D fixes the input. After undoing the net Clifford, applying D and then Hadamards makes the entire amplitude vector real. The solver uses binary elimination on wire columns and tracks which wires realize the required phase parity. It tests all generators, including those invisible to the original observable.

For real normalized amplitudes aᵧ, the outcome probabilities are aᵧ². At a regular point with all probabilities positive, the classical Fisher matrix is 4 Σᵧ (∂aᵧ)(∂aᵧ)ᵀ. Normalization gives Σᵧ aᵧ ∂aᵧ = 0, so this is also the pure-state quantum Fisher matrix. At zero the basis probabilities are uniform and regular. The score of pulse j then has the factor (−1)^(xⱼ·y), with coefficient scaleⱼ times i^(pⱼ−1−|xⱼ ∩ v|), a real sign times scale. Grouping equal masks and parameter slots gives the score rows. Orthogonal parity characters imply that summing the outer products of the rows gives the Fisher matrix at zero. The complete set of masks suffices at general angles because the state before the Hadamards has support in the linear span of the masks. Its Fourier amplitudes depend only on those parities. The score evaluated at zero is a local estimator. At finite angles its mean can be biased. At zero-probability outcomes the regular-point formula needs separate treatment.

This is a sufficient certificate. Failure leaves open other circuits, changes of basis or local solutions. Success can also give a singular Fisher matrix when parameters cancel or act identically. The API returns None for an unsatisfied certificate and an error for invalid input or budget overflow. It shares the response frame limits, with at most 511 nonzero rotations, 65,536 wires or slots and 1,048,576 gates. It does not attempt to minimize the number of Y wires or the weight of the measured parities.

## Checks and practical limits

- On [144 seeded small circuits](small.csv), 59 met the condition. At 3, 6 and 10 rotations respectively the counts were 35, 16 and 8 out of 48, across widths 4, 6 and 9. Seeds are reused across depths. Dense state and derivative vectors independently checked every entry of the quantum and classical Fisher matrices at zero and two nonzero settings for each accepted circuit. Maximum difference was below 2.40 × 10⁻¹⁴. Every zero-point score agreed within 1.78 × 10⁻¹⁵. Declines include cases that a more flexible test could handle.
- [PauliPropagation.jl 0.9.2](https://github.com/SparqleSim/PauliPropagation.jl/tree/v0.9.2) independently evaluated all 255 nontrivial moments and eight derivatives at four ladder settings using its untruncated [rewind gradient](https://sparqlesim.github.io/PauliPropagation.jl/stable/api/Gradients/). Maximum differences were 2.78 × 10⁻¹⁷ and 4.45 × 10⁻¹⁶ respectively. Quantsim supplied the basis and queries. This [check](peer.csv) compares results after design. It gives no timing or exclusivity claim.
- The [wide echoes](wide.csv) use the same eight-edge pulse schedule on 64–8,192 wires after scrambling the two halves of a maximally entangled register. At 8,192 wires and 703,678 gates, design took 9.00 ms (median of five native builds after parsing). All-X measured four directions to first order. Three Y wires brought the rank to eight. An independent calculation evolves the state and all tangents in an orthonormal basis of ordered edge products acting on the entangled state. All four Fisher matrices agree within 3.78 × 10⁻¹⁵ on the widest circuit. The 9.00 ms covers design alone. Computing all moments to simulate the shots is additional work, exponential in the number of independent parities for this driver. The design and processing of a physical shot need no moment table.
- With independent bit-flip probability e, a parity of weight w loses a factor (1−2e)ʷ in its mean. Information at zero for an isolated parity loses the square of this factor. The ladder retains 92.24% per direction at e = 1%. On the scrambled example, a parity needs up to 4,151 bits. At e = 0.1% the largest retained fraction is below 8 × 10⁻⁸ and individual sign accuracy is near chance. Extremely small factors can round to zero in the noise table. **The length of the parity determines whether the theoretical gain survives measurement noise.**
- Only simulated coherent errors with known axes, ideal preparation and gates, and independent symmetric readout flips were tested. Device drift, correlated and asymmetric errors, imperfect basis rotations, unknown axes and parameter crosstalk need separate checks. This is a candidate experiment for a small processor. There are no device data. A useful next test is to vary the error model while keeping the measurement fixed and see whether it falsely attributes an unmodeled error to a calibrated control.

## Related work and replay

[Imaginarity-free multiparameter estimation](https://quantum-journal.org/papers/q-2022-03-10-665/) establishes the real-model principle for optimal measurements. [Symmetry-induced measurements](https://www.nature.com/articles/s41467-026-73507-0) investigate constructive optimal readout. [Practical Hamiltonian learning](https://www.nature.com/articles/s41467-023-44008-1) studies simultaneous estimation with Pauli measurements. [pyGSTi](https://pygsti.readthedocs.io/en/docs-preview/markdown/guides/gst/FiducialsAndGerms.html) already designs experiments to reveal gate errors. Our experiment connects a binary test on an authored circuit to actual basis gates, score parities, an information certificate and simulated signed calibration. Novelty of this combination has not been established.

From this directory, with the [parent prerequisites](../README.md), run

```sh
python build.py /tmp/readout
for study in small wide noise blind; do
  python study.py /tmp/readout/worker "$study" > "/tmp/$study.csv"
done
python ../../maxcut/check_wasm.py real_readout
```

For the optional peer check use Julia 1.12.7 and PauliPropagation 0.9.2 (package tree a11f12b0df06b693fe068e75d72902e803e3b7b6) in an isolated Julia project, then run `python verify.py /tmp/readout/worker /path/to/julia` with JULIA_PROJECT set. The Rust crate has no Julia dependency.

The [input preparation experiment](inputs/README.md) tests confounding between two rails and a spectator coupling at a fixed shot budget.

[Changing the entangled reference](reference/README.md) separates both rails in one setting and tests the same search on mixed circuits.

[Joint parity factorization](joint/README.md) identifies independent measured groups inside physically connected encoded circuits.
