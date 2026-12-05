# How much of the past does a calculation need?

5 December 2026 · Quantsim 0.4.5 development checkout based on d845f84 · macOS arm64 · Rust 1.99.1 · one native worker

A 157-qubit test had 260 independent binary choices in its calculation. At the busiest rotation, only 18 choices still mattered. **Once the last factor that reads a choice has been processed, its bit can store a later choice.** This improves the opt-in planner for a Pauli expectation and its parameter derivatives. The [previous change](../joins/README.md) combined histories with the same remaining choices. This change makes the surviving histories cheaper to store, sort and move.

## The information crossing a cut

Imagine pausing halfway through the calculation. Two different histories can allow exactly the same set of futures. To enforce the constraints, remembering which set is allowed suffices. In the binary linear part of this problem we can count those sets exactly.

Take the allowed strings of selection, commutation and sign bits after the input constraint and before applying the local rotation weights. They form an affine binary space C. Let P and F be its projections onto the factors before and after a cut. The number of distinct continuation sets is 2ᵇ, where **b = dim P + dim F − dim C**. For a fixed prefix the compatible suffixes form a translate of the subspace of suffix changes possible with a zero prefix change. That subspace has dimension dim C − dim P. The distinct translates partition F. For uniform strings in C, b also equals the mutual information between the prefix and suffix in bits. No distribution on physical measurement outcomes is assumed.

This is the [state space theorem for linear codes](https://ocw.mit.edu/courses/6-451-principles-of-digital-communication-ii-spring-2005/1b67ae9f5c124c3bd56c8649afa5af47_chap10.pdf#page=3). The [existing basis reduction](../../../../crates/quantsim_core/src/core/pauli_response/span.rs) gives each coordinate a distinct first and last use. Coordinates that start by the cut count dim P, and coordinates ending after it count dim F. Their overlap is b. We extended the exhaustive small-space test to group prefixes by their actual sets of suffixes at every cut in 32 seeded examples and verify the count. This gives a precise lower bound on fixed-length labels that distinguish all continuation sets for the linear constraints in a fixed factor order. Weighted histories can disappear or give equivalent contributions, and a different order can change b. Total simulator memory also includes the number of histories and the saved arithmetic.

## Turning the count into storage

The [planner](../../../../crates/quantsim_core/src/core/pauli_response/contract/reachable.rs) assigns a slot at first use, remaps all three factor masks and releases the slot after last use. The peak includes a new choice **during** a factor, before expiring choices are cleared. The constant has its own slot. By [interval partitioning](https://www.cs.princeton.edu/~wayne/kleinberg-tardos/pearson/04GreedyAlgorithms.pdf#page=12), a free slot exists whenever fewer than 63 choices occupy the available variable slots. Overlapping choices always get distinct bits. Projection clears expired values before reuse. All parity tests and equality tests at the same step are preserved. If a 64th choice overlaps, the original eight-word walk handles the whole plan. The [profile](profile.csv) found peaks up to 25 in the 118 earlier circuits that reached this walk and 13–18 in all 12 new circuits. The 63/64 boundary is covered by a synthetic regression.

One native entry, including its arithmetic reference, shrinks from 72 to 16 bytes. Two full layers of 16,384 entries each shrink from 2.25 to 0.50 MiB before any join table. The batch schedule retains the previous capacity formula using the wide entry size. The original work and entry limits are unchanged. Relabeling can reorder equal-key sums and batch membership. The math uses all terms, and floating-point results can differ in the last bits. The saved formula still includes contributions with zero value and nonzero derivative.

## Measured effect

| Circuit | Qubits | Total / peak choices | Original build ms | Pack by total ms | Recycle bits ms | Peak RSS MiB, original → recycled |
|---|---:|---:|---:|---:|---:|---:|
| Random mixed, 9105 | 7 | 35 / 15 | 28.16 | 19.35 | 19.27 | 14.78 → 11.58 |
| Twelve blocks, three controls, 11003 | 87 | 102 / 18 | 17.67 | 17.45 | 11.18 | 15.31 → 13.31 |
| Three blocks with spectators | 149 | 200 / 15 | 38.09 | 38.06 | 27.47 | 18.23 → 17.08 |
| New, 22 blocks, 14009 | 157 | 256 / 18 | 21.91 | 21.75 | 14.27 | 19.31 → 16.27 |
| New, 22 blocks, 16007 | 157 | 260 / 18 | 20.11 | 20.55 | 15.92 | 14.09 → 12.17 |

Packing by total uses one word only if the entire basis fits. This captures the gain on the small random example. Recycling extends the gain to circuits with hundreds of choices. The median per-case ratios below compare recycled to original after taking medians of three fresh processes per method in rotating order. Each process builds one plan and evaluates four bindings four times. Reuse excludes the first cycle. Batch time includes the build and all 16 evaluations.

| Suite | Accepted, all methods | Build time ratio | Reuse time ratio | Batch time ratio | Peak RSS ratio |
|---|---:|---:|---:|---:|---:|
| [Previous circuits](trials.csv) | 103/125 | 0.754 | 0.996 | 0.809 | 0.861 |
| [New shared controls](fresh.csv) | 12/12 | 0.823 | 1.007 | 0.859 | 0.907 |

Ratios are for accepted circuits. All 22 previous refusals remain, with median time to decline 0.638 times the original. New cases use four seeds and three related sizes per seed, 10–22 distinct seven-wire blocks and 1–3 shared controls. Each has one block with 34 rotations and 20 in each remaining block. Median planning time on these cases also fell 17.3% relative to packing by total. The benefit varies, including a nearly flat build on seed 15013 with ten blocks. Reuse shows no consistent gain. On the 260-choice case it rose from 275 to 311 µs. Three trials provide indicative local timings. The measurements cover a single observable and its four derivatives. The editor, general amplitudes and sampling are unchanged.

Every accepted value and derivative was checked against independent dense tangent states or products conditioned on the same control sector. Maximum absolute errors across both suites were 4.19 × 10⁻¹⁴ for a value and 8.80 × 10⁻¹⁴ for a derivative (rounded up). [Earlier](deltas.csv) and [new](fresh-deltas.csv) direct comparisons found 106 of 115 accepted cases bit-identical at every binding. The largest change in either quantity was below 2.23 × 10⁻¹⁶. A second regression holds one sign and commutation control across 200 short-lived choices and checks both walks against an analytic derivative.

The next question is how many distinct **weighted** continuations survive the nonlinear legality rules. A diagnostic could count prefixes with no legal completion before building their arithmetic. The 22 work refusals and a control group of successful plans would show whether a backward check can pay for itself. A pruning rule must hold for every binding to preserve derivatives at zero.

## Replay

To replay this snapshot from the scheduling experiment, first apply its [reverse patch](../legality/base.patch).

Use the [parent build instructions](../README.md) in separate copies with distinct target directories. Build slots from current source. Build base after applying [base.patch](base.patch), and the diagnostic by applying [profile.patch](profile.patch) on top of base. Apply [width.patch](width.patch) to current source for the timing-only control. Run from the parent benchmark directory with NumPy available.

```sh
for suite in joins slots; do
  python "$suite.py" /tmp/base/worker /tmp/width/worker /tmp/slots/worker > "/tmp/$suite-trials.csv"
  python "$suite.py" deltas /tmp/base/worker /tmp/slots/worker > "/tmp/$suite-deltas.csv"
done
python slots.py profile /tmp/profile/worker > /tmp/profile.csv
python ../maxcut/check_wasm.py pauli_response
```
