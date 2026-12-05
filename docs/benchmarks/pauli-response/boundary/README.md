# How much of the past can the next step distinguish?

5 December 2026 · Quantsim 0.4.5 development checkout based on d845f84 · macOS arm64 · Rust 1.99.1 · one native worker

Suppose the next operation only checks whether an odd number of earlier choices were made. It treats 00 and 11 alike. It also treats 01 and 10 alike. We can add the signed contributions within each pair and carry one bit forward. Even a hundred connections can ask the same question. The cost grows when later operations ask **independent** questions about earlier choices.

We tested this idea on a global spin measurement and its four derivatives. In the original ordering the previous planner declined all 23 wide instances. A change of binary coordinates recovered **14 of 21 at 64 qubits and both at 128 qubits**, within the same per-attempt limits. Six remaining instances exceeded a table width limit and one exceeded the cumulative work limit. Declines return no numerical answer. This measures the coverage of the opt-in Pauli response API. Full states, sampling, and the editor are outside the experiment.

## Separating size from difficulty

Split the wires into two halves. Rotate every left wire about Y. Rotate every right wire about Y with its sign controlled by the parity of its left neighbors. Repeat both layers, starting from zero, and measure the product of Z on all wires. Each layer shares one angle with fixed signed per-pulse scales. Start with two fully connected bipartite blocks. Exchange endpoints of pairs of links while preserving every degree. Within each seed and width the pulse count, number of links, scales, parameter bindings and readout stay fixed. All 64-qubit cases have 128 rotations, 512 links and 64 free binary choices after imposing the input constraints. The 128-qubit cases have 256 rotations and 2,048 links. The graph, and hence the answer, can change with rewiring.

| Qubits | Seed | Exchanges | Peak shared bits | Build ms | Reuse µs | Peak RSS MiB |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 311 | 0 | 4 | 0.23 | 6.50 | 2.45 |
| 64 | 311 | 1 | 6 | 0.39 | 36.19 | 2.75 |
| 64 | 311 | 2 | 8 | 0.78 | 101.29 | 3.23 |
| 64 | 311 | 3 | 10 | 2.45 | 361.79 | 5.11 |
| 64 | 311 | 4 | 12 | 4.42 | 823.69 | 8.36 |
| 64 | 311 | 8 | 20 | declined | — | — |
| 128 | 809 | 0 | 4 | 0.61 | 12.38 | 2.88 |
| 128 | 809 | 2 | 8 | 2.01 | 221.06 | 5.03 |

Three fresh processes per method, alternating order, with 15 evaluations per process cycling through three bindings including zero. Build is plan construction. Reuse includes the expectation and all derivatives and excludes the first three evaluations. Table entries are medians across processes, using within-process medians for reuse. RSS is the whole worker peak. The [raw trials](trials.csv) include times and RSS for refusals. The old planner failed quickly on wide inputs, so a speedup ratio would be undefined. The extra attempt also costs time on inputs it cannot recover.

## What can be proved

After Clifford propagation and the input constraints, each rotation reads binary linear forms in the remaining free bits, plus known offsets. These determine the branch, commutation and sign. Stack the forms in a matrix and split its rows at a boundary into past P and future F. The number of independent bits shared across that cut is

\[
b = \operatorname{rank}(P) + \operatorname{rank}(F) - \operatorname{rank}([P;F])
\]

over the binary field. For a given past output, the allowed future outputs form a translate of F(ker P). There are exactly \(2^b\) distinct such translates, since the dimension of F(ker P) is the joint rank minus the past rank. This is the [state space theorem for linear codes](https://ocw.mit.edu/courses/6-451-principles-of-digital-communication-ii-spring-2005/1b67ae9f5c124c3bd56c8649afa5af47_chap10.pdf#page=5). Its minimum applies to representing the allowed form sequences in a fixed order. Numerical cancellations and alternative factorizations can simplify a scalar further. These bits measure linear dependencies. They do not measure Shannon entropy, entanglement or a universal memory lower bound.

For the experiment let B be the right-by-left adjacency matrix. Each wire's two branch selections must agree for its X component to vanish at the input. Call the left and right selections x and y. In the grouped calculation the right side observes y and Bx, the left side observes x and Bᵀy. With m wires per half and binary rank r of B, each side sees m+r independent bits, and together they see 2m. The middle cut therefore carries **2r bits**. The script computes ranks at every cut independently of the Rust plan.

The [Rust implementation](../../../../crates/quantsim_core/src/core/pauli_response/span.rs) groups forms with the same linear selection mask, then performs forward and backward binary elimination to give basis vectors distinct starting and ending positions. At every cut the vectors starting before it span the past projection and those ending after it span the future projection, with independent projections in each case. Exactly b vectors cross the cut. Eliminating by end position lets a choice disappear once all its factors have been accounted for. The transformation is invertible and preserves the affine offset. The existing compiler recomputes the entire phase and differentiates the same weighted sum. There is no truncation or graph recognizer. This basis is tried only after earlier contraction attempts fail and enumeration is too large. Each attempt retains the 14-bit scope and 2¹⁹ weighted visit limits. The planner reports the final attempt's refusal if it fails.

## Why the widest cut is only part of the story

An exploratory control reordered commuting pulses within layers, keeping each pulse on its original wires with its original scale. It grouped identical neighborhoods, putting the most frequent ones near the outer ends of the factor order. The observable and its derivatives are unchanged at every angle. For each group j we count the independent bits spanning the group, using the cut formula with j included on both sides. Summing two to the power of this count over groups gives the number of potential local assignments across the sweep. This is a structural estimate. The compiler charges actual table visits weighted by factor count.

| Seed, four exchanges | Peak shared bits, both orders | Potential assignments, given → grouped | Reuse µs, given → grouped |
|---:|---:|---:|---:|
| 311 | 12 | 151,880 → 46,664 | 823.69 → 1,048.85 |
| 809 | 12 | 205,640 → 77,336 | declined → 1,936.31 |
| 1259 | 8 | 21,888 → 3,768 | 121.42 → 69.17 |

For seed 809 the original order exhausted the weighted visit budget. Grouping fit at 11.33 MiB peak RSS. For seed 311 even the compiled operation count fell (82,525 → 68,723), yet reuse slowed in all three paired trials. The reason is unresolved. Grouping stays in the benchmark. A useful next test is to profile the operations and memory accesses in these two plans, then test a choice of factor order on unseen layouts without moving physical gates. Peak width, cumulative build work and repeated evaluation time deserve separate predictions.

## Independent verification and replay

The Python reference follows ket and bra histories in the computational basis. It aggregates left histories by three parity vectors and evaluates the conditional right rotations analytically. Complex-step differentiation supplies the four derivatives. It uses binary64 and is limited to rank six in this script. A separate dense state and tangent calculation on 27 small bindings (12 wires) checked the reference to 1.58 × 10⁻¹⁴ maximum absolute discrepancy. Across all accepted trials the worst absolute differences from the [reference values](reference.csv) were 1.28 × 10⁻¹⁵ for the observable and 8.00 × 10⁻¹⁵ for any derivative. Refused cases have no accuracy claim. The Rust tests separately compare an eight-wire recovery with individual gate shifts and verify the cut identity at every split of 32 random binary systems by explicit enumeration.

Build the current worker with the [parent instructions](../README.md). In a disposable copy of the same development tree apply [baseline.patch](baseline.patch) at the root and build a second worker. From the parent benchmark directory run

```sh
python boundary.py /tmp/original/worker /tmp/response/worker /tmp/reference.csv > /tmp/trials.csv
python ../maxcut/check_wasm.py pauli_response
```

The [follow-up on repeated arithmetic](../tape/README.md) profiles the seed 311 slowdown and tests eliminating unused and duplicate expressions. To replay the timings here, first restore the earlier arithmetic compiler using its [baseline patch](../tape/base.patch) in both disposable copies.
