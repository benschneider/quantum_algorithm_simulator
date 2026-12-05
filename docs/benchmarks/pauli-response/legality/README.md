# Reject an impossible history as soon as the decision is known

5 December 2026 · Quantsim 0.4.5 development checkout based on d845f84 · macOS arm64 · Rust 1.99.1 · one native worker

The [last experiment](../slots/README.md) made each history smaller. This one shortens the time a history spends in the calculation. Suppose a choice is already incompatible with a later rotation. If three more choices come first, the planner might build up to eight descendants before discarding them. **Check the incompatibility before making those copies.** A sign that depends on a later choice can be applied when that choice is known. The circuit itself runs in its authored order. Scheduling applies to a sum derived from the circuit in the opt-in Pauli expectation and gradient planner.

## What we measured

| Circuits with a plan under the same limits | Original | Move complete factors | Move factors and transfer crossed signs |
|---|---:|---:|---:|
| Previous mixed and structured circuits | 115/137 | 117/137 | 119/137 |
| New mixed circuits | 20/40 | 20/40 | 22/40 |
| New circuits with shared controls | 4/12 | 6/12 | 6/12 |
| Total | 139/189 | 143/189 | 147/189 |

All 139 previous successes remained accepted. All 42 remaining refusals exceeded the work budget. One recovered case has three seven-wire blocks with a common control. The original exceeded the allowance of 524,288, as did the version that waited for every sign. Transferring the signs took 481,373 units, 17.93 ms to build, 498 µs to evaluate the observable and four derivatives, and 14.44 MiB peak RSS. A new nine-wire mixed case (18302) similarly fit in 481,076 units. Other simulators, including dense evolution at small widths, can compute results even when this particular planner declines.

| Median change on previously accepted cases | Counted work in affected planner | Build time | Peak RSS | Saved operations | Reuse time | Build + 16 evaluations |
|---|---:|---:|---:|---:|---:|---:|
| Earlier suite | −11.3% | −3.8% | −5.3% | +2.5% | +6.2% | −2.9% |
| New suite | −12.8% | −4.7% | −5.4% | +1.7% | +4.4% | −2.3% |

Each column is a median of per-case ratios against the original. Work covers the 108 earlier and 24 new successes that reached this planner. It fell on 105 and 23 respectively, and stayed equal on the others. Other columns include all 115 earlier and 24 new successes. Reuse measures a single evaluation of a saved formula after warmup. The [trials](trials.csv) rotate the method order over three fresh processes per case. Each process evaluates four bindings four times. The [profile](profile.csv) counts candidate transitions, merges and batches. Ordering, allocation, sorting and scans cost time outside that counter. The underlying limits of 16,384 entries per layer and 524,288 units of work are unchanged. The new schedule has a one-time sort and visits the original sign dependencies, with at most 511 rotation factors.

**The trade-off is repeated evaluation.** The planner discards dead branches sooner, but changing the order of products and sums can increase the number of operations left in the saved formula. The largest reuse slowdown in the new suite was 52% across three trials. A workload with many parameter updates can lose the planning gain. The change was retained for the added coverage and lower median cost for the tested batch of 16. A useful next test would combine successive scalar weights shared by many histories before multiplying them into the accumulated weights. Measure saved operations and time for long batches as well as build time.

The 137 earlier circuits combine the [join](../joins/README.md) and [lifetime](../slots/README.md) suites. We selected the rule before generating the 52 new cases. The 40 mixed circuits have 6–12 wires, 34–48 rotations and interleaved Clifford gates. The other 12 use four seeds with 3, 12 or 18 distinct eight-wire blocks, each layout with 1, 2 or 3 shared control wires respectively. One block has 38 rotations and each remaining block has 23. The three layouts for one seed are related. Results are local to these stress tests.

## Why the sign can move

After propagating the measured Pauli through the circuit and imposing the input constraint, a term is a product of scalar factors. At rotation i, sᵢ records whether the sine branch was selected and aᵢ records anticommutation. The pair (sᵢ, aᵢ) selects zero, one, cosine or sine. In particular (1, 0) gives zero for every angle. The selected sine also carries a fixed phase and a sign (−1)^(sᵢ zᵢ), where zᵢ is a parity of earlier selections and possibly a constant. All these bits are affine functions of the free coordinates.

The [scheduler](../../../../crates/quantsim_core/src/core/pauli_response/contract/reachable.rs) keeps the original order of first appearances of the free coordinates. It places each factor at the first step where its projected selection and commutation inputs are available, preserving original order on ties. The introducing selection comes first in its group. A sign dependency on selection j contributes (−1)^(sᵢ sⱼ). If the schedule places j after i, remove sⱼ from zᵢ and add sᵢ to zⱼ, both by XOR. The net change to the sign exponent is sᵢ sⱼ + sⱼ sᵢ = 0 modulo two. Each crossed pair is handled once, and constants and fixed phases stay with their original factor. After the transfer every sign depends only on earlier selections. The planner recomputes the live coordinates and validates the single-choice introduction invariant.

This preserves the scalar product for each assignment and all angles, hence also its derivatives. No small weight is dropped. Sums and products can be regrouped in floating point. A Rust test checks all 64 assignments in each of 16 seeded examples with 72 factors, affine offsets and dependencies spanning several machine words. It checks the sign parity, projected inputs and coordinate order. In the benchmark, every accepted expectation and every gradient component was compared with independent dense tangent states or products averaged over common control sectors. Maximum absolute errors were below 4.19 × 10⁻¹⁴ and 8.75 × 10⁻¹⁴ respectively. The [direct comparison](deltas.csv) with the original found 12 of 139 bit-identical cases and a maximum component change below 1.34 × 10⁻¹⁵. General amplitude and sampling code is unchanged.

## What we ruled out

- Greedily introducing a choice that unlocks many nearby factors lost 24 previous successes on the 137 earlier cases. Its score gives more weight to factors with fewer missing choices. It can interleave independent regions and leave more choices live. Allowing the new choice to enter through any of the three inputs also lost 24. Keeping the introduction order was effective here. There is no proof that this schedule is optimal or preserves coverage on every input.
- A separate early legality check keeps the original arithmetic order. In a [diagnostic](checks.csv) it cut median counted transitions and merges by about 29% on earlier successes reaching the planner when the extra checks were free. Charging one unit per predicate tested reduced coverage from 115 to 114. Checking only across [two, three or four intervening introductions](distances.csv) gave 116, 116 and 115 successes respectively. Moving the factor itself performs the check once. The uncharged version is a diagnostic of avoidable work.
- The schedule detects conflicts when a single rotation has known inputs. Conflicts that require combining several future conditions can remain. The measured reduction in work also includes changes to merging and batching. It gives no exact count of all prefixes without a legal completion.

## Replay

To replay this snapshot from the product sharing experiment, first apply its [reverse patch](../products/base.patch).

Use the [parent build instructions](../README.md) with isolated source and target directories. Build final from current source. For base or whole apply the corresponding [base](base.patch) or [whole](whole.patch) patch to current source. For greedy, general or charged apply the named patch to base. For uncharged apply its patch on top of charged. For the distance probes replace the condition `time + 1 < k` in charged with `steps[time+1..=k].iter().filter(|st| st.branch).count() >= N` for the stated N. The [profile patch](profile.patch) applies to each variant. Diagnostic probes used a standalone optimized build of the same Rust module and worker protocol, while timings used the full library. From the parent benchmark directory run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python legality.py /tmp/base/worker /tmp/whole/worker /tmp/final/worker > /tmp/trials.csv
python legality.py deltas /tmp/base/worker /tmp/final/worker > /tmp/deltas.csv
python legality.py profile /tmp/base/diag /tmp/whole/diag /tmp/final/diag /tmp/greedy/diag /tmp/general/diag > /tmp/profile.csv
python legality.py profile /tmp/charged/diag /tmp/uncharged/diag > /tmp/checks.csv
python legality.py profile /tmp/count2/diag /tmp/count3/diag /tmp/count4/diag > /tmp/distances.csv
python ../maxcut/check_wasm.py pauli_response
```
