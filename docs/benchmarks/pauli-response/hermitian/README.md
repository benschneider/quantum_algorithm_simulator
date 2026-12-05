# A phase can be carried separately from its magnitude

5 December 2026 · Quantsim 0.4.5 development checkout based on d845f84 · macOS arm64 · Rust 1.99.1 · one native worker

The [previous experiment](../tape/README.md) found that two plans used only real numbers after removing unused work. We asked what happens when a circuit really does need imaginary factors. On a random four-wire circuit, **301 of 1,180** live intermediate results were purely imaginary. We could still use one real number for each. The compiler tracked the quarter turns separately, combined them before evaluation and reduced the plan to **657 operations**. It retained the sign from two imaginary factors multiplying to a negative real number.

## What makes this possible

The opt-in Pauli response solver measures a Hermitian Pauli string on the all-zero input after Clifford gates and rotations about Hermitian Pauli strings. Its plan expands the measurement backward. Clifford conjugation preserves Hermiticity. At a rotation about P, the unchanged operator Q is Hermitian. The selected branch is iPQ and exists only if P and Q anticommute. Its adjoint is −iQP = iPQ. By induction each valid path has a Hermitian Pauli label with a real trigonometric weight. The input constraint keeps diagonal labels, whose expectations are ±1 before weighting. **Every allowed complete monomial has an even power of i.** This is stronger than knowing that the final sum is real. It does not depend on a particular parameter binding.

The factors split that power among several tables. A table entry after elimination is a sum of partial products, all with the same remaining boundary assignment. Any allowed exterior product multiplies each partial product in that entry. If two partial products had opposite phase parity, one of the two completed paths would have odd phase. Hence such an entry has no allowed exterior product. Equivalently, at any contributing intermediate sum both summands lie on the same axis of the complex plane. Their signs may differ. This argument uses the structural zero for a forbidden selection and treats sine and cosine as formal real inputs. Cancellations at an individual angle play no part.

The [Rust implementation](../../../../crates/quantsim_core/src/core/pauli_response/contract.rs) stores an arithmetic node index and a two-bit exponent together in each temporary factor entry. Multiplication adds exponents modulo four. Addition factors out the common phase, turning opposite signs into subtraction. A special marker for opposite parities propagates until it meets a structural zero. The compiler checks that the final result has even phase and no marker. This preserves a negative root sign in both the value and the initial adjoint. The saved plan needs only real inputs, addition, subtraction and multiplication. It has no runtime phase tags. Per saved node, its forward value and reverse derivative buffers together need **16 bytes**, down from 32. The size of the original circuit and the temporary factor tables is unchanged.

This is an application of Hermiticity to the intermediate arithmetic of a specific expansion. It does not imply real wavefunction amplitudes or extend automatically to an arbitrary complex tensor contraction. The editor, sampling, explicit path enumeration and general amplitude readout are unchanged.

## Measurements

The baseline already prunes and shares arithmetic. The middle version labels each live node as real or imaginary after building that same plan, preserving its operation count and using a negative product for two imaginary operands. The final version factors phases out while constructing the plan. It can bypass a multiplication by a unit phase and share a real expression appearing with different signs. Cache collisions can also change the degree of sharing. The [axis profile](grades.csv) counts the original live nodes on the imaginary axis. All 12 random mixed cases and both product controls had them.

| Circuit | Complex µs | Real buffers µs | Phase tags µs | Build + 24 evaluations ms, complex → tags | Peak RSS MiB, complex → tags |
|---|---:|---:|---:|---:|---:|
| 4 wires, mixed 311 | 13.99 | 7.92 | 3.75 | 1.13 → 0.78 | 2.41 → 2.25 |
| 64 wires, product | 27.22 | 17.85 | 10.72 | 1.33 → 0.94 | 2.83 → 2.73 |
| 64 wires, 311 given | 71.29 | 50.93 | 51.00 | 6.28 → 5.64 | 3.58 → 3.35 |
| 64 wires, 311 grouped | 36.29 | 24.49 | 23.35 | 3.95 → 3.59 | 3.08 → 2.96 |
| 128 wires, 4003 given | 98.37 | 72.86 | 74.61 | 4.81 → 4.21 | 3.91 → 3.71 |
| 4,096-wire deep echo | 32.08 | 24.02 | 16.51 | 5.76 → 5.35 | 20.34 → 20.43 |
| 8,192-wire echo | 32.66 | 24.23 | 16.54 | 9.98 → 9.42 | 36.69 → 36.70 |

The [timed sweep](trials.csv) uses the [prior protocol](../tape/README.md) of six fresh processes in balanced order for each of three methods, four bindings per circuit repeated six times, and the median evaluation time after the first cycle. An evaluation includes the measurement and all derivatives. Batch time includes planning, 24 evaluations and dropping the plan, excluding input parsing and output. RSS is the worker peak. We retained the 21 prior fixtures and added 12 mixed cases plus two phase-sensitive products. The mixed cases alternate random Clifford gates and signed rotations about random Pauli strings. Their independent reference uses a computational basis state and its derivatives. The product checks the analytic Bloch vector after Rx(a), three Z rotations totaling 3b/4 and Ry(c) on each wire. Its global Z expectation is (cos(a)cos(c) − sin(a)sin(3b/4)sin(c)) raised to the wire count. At b = 0 the sine term still contributes to the derivative.

All three methods accepted the same 34 of 35 layouts. The original order for crossing seed 809 still exceeded the weighted visit budget. Across the 34 accepted layouts the median ratio of complex to tagged evaluation time was 1.50, ranging from 1.29 to 3.73. The median batch ratio was 1.10, with one slower batch. These are unweighted ratios of case medians for this suite. In the biggest echo the input and planning dominate, so the twofold improvement in reuse saved about 6% on the batch and had negligible effect on peak RSS. The tagged measurement equaled the baseline numerically at every tested binding. The largest absolute gradient change was 4.45 × 10⁻¹⁶. Maximum absolute errors against the independent references were 3.56 × 10⁻¹⁵ for the value and 1.16 × 10⁻¹⁴ for any derivative.

## Held-out random circuits and the next limit

After selecting the implementation we generated [128 more circuits](stress.csv) of 2–10 wires and 14–32 rotations, with fresh seeds, random Clifford gates and four shared parameters. Each accepted circuit was checked at zero, small angles and larger angles against dense evolution and its tangent states. Both versions used contraction for 95, returned without contraction for 16 and declined 17. Numerical values agreed with the baseline, including 22 zero results whose sign bit changed. Maximum absolute errors against dense were 2.67 × 10⁻¹⁵ and 4.22 × 10⁻¹⁵ for the value and a derivative respectively. The largest change in a derivative from the baseline was 3.34 × 10⁻¹⁶. Rounding can differ because sharing changes the accumulation of derivative contributions. The declined cases have no numerical result.

The 17 refusals involved only 6–10 wires but left 17–23 free bits in the path constraints. The ordinary dense solver can easily handle those widths. For the path solver, one possibility is to use evenness of the final phase as an extra linear equation before elimination. Its quadratic terms have even coefficients and vanish modulo two. We have not tested whether this equation is independent often enough to help. The tagged compiler preserves the current scope and work limits.

## Replay

Build the worker in three separate copies using the [parent instructions](../README.md), with separate target directories. Apply [base.patch](base.patch) for the complex version or [grade.patch](grade.patch) for the real buffers only. For a separate diagnostic build apply [profile.patch](profile.patch) on top of grade.patch. From the parent directory run

```sh
python hermitian.py /tmp/base/worker /tmp/grade/worker /tmp/tag/worker > /tmp/trials.csv
python hermitian.py profile /tmp/profile/worker > /tmp/grades.csv
python hermitian.py stress /tmp/base/worker /tmp/tag/worker > /tmp/stress.csv
python ../maxcut/check_wasm.py pauli_response
```

The [reachable assignment sweep](../reachable/README.md) tests the phase equation and the 17 declined cases. To replay the original results here, first apply its [baseline patch](../reachable/base.patch) in each disposable copy.
