# Which parts of a calculation actually reach the answer?

5 December 2026 · Quantsim 0.4.5 development checkout based on d845f84 · macOS arm64 · Rust 1.99.1 · one native worker

The [rewiring experiment](../boundary/README.md) found two ways to calculate the same 64-qubit measurement. Grouping commuting pulses reduced the plan from 82,525 operations to 68,723, yet reuse slowed down. We followed the dependencies backward from the answer. Only 29,691 operations in the given order and 15,862 in the grouped order could affect it. A later impossible branch can disconnect a whole calculation that was built earlier. Even among the surviving operations, many compute exactly the same sum or product.

**If the formula for a measurement never uses an intermediate result, neither do its derivatives. If two expressions are identical for every angle, we can compute them once and add up the derivatives from every use.** This applies to the arithmetic left after contraction, across circuit families and parameter settings. An expression that happens to equal zero at one angle must stay if it contributes to the formula. For example, sin(0) is zero and its derivative is one.

## Controlled comparison

Each row times the same observable and all four (crossings) or eight (echoes) shared parameter derivatives. The three implementations use the same factor order and planning budgets. The middle version only removes unreachable nodes. The final version also shares expressions during compilation. Grouping pulses remains a benchmark control. Seeds 4001 and 4003 were added after choosing the implementation.

| Circuit | Original µs | Prune only µs | Prune + share µs | Build + 24 evaluations ms, original → final | Peak RSS MiB, original → final |
|---|---:|---:|---:|---:|---:|
| 64 wires, 311 given | 797.42 | 301.16 | 72.60 | 24.07 → 6.23 | 8.95 → 3.58 |
| 64 wires, 311 grouped | 867.61 | 185.80 | 35.57 | 24.20 → 3.91 | 7.34 → 3.09 |
| 64 wires, 809 grouped | 1,540.51 | 449.51 | 65.88 | 43.09 → 7.10 | 11.35 → 3.55 |
| 64 wires, 4001 given | 476.04 | 262.07 | 86.54 | 14.69 → 5.42 | 5.77 → 3.52 |
| 128 wires, 4003 given | 284.91 | 246.45 | 99.76 | 9.12 → 4.89 | 5.12 → 3.92 |
| 4,096-wire deep echo | 39.46 | 32.72 | 31.94 | 5.84 → 5.60 | 20.30 → 20.31 |
| 8,192-wire echo | 35.22 | 33.85 | 32.69 | 9.87 → 9.91 | 36.66 → 36.70 |

Medians of six fresh processes per case and method, covering all six permutations of the three methods. Each process cycles through four points six times, including zero angles. Reuse is the median after the first cycle. Batch time is the worker's elapsed time from starting the build through evaluation and plan destruction, excluding parsing and output. RSS is the process peak. The [raw trials](trials.csv) include cold evaluations, build times and all 21 layouts. The timer excludes generating the independent reference.

For seed 311 the final plans have 14,277 and 6,498 operations respectively. On the fresh 128-wire given layout the build rose from 2.11 to 2.40 ms, so the benefit there depends on reuse. In the 8,192-wire echo, pruning removes 383 nodes and sharing removes just one more. Building dominates its batch and there is no clear batch gain. All methods decline seed 809 in its given order at the existing work limit. Shrinking the arithmetic plan does not shrink the factor tables used to find it.

## Checking the slowdown

A separate [instrumented baseline](instrument.patch) times the original 311 plans. Reserving, clearing and freeing the two buffers together took about 6–8 µs. With fresh buffers the forward pass rose from 376 to 438 µs on grouping and the reverse pass rose from 408 to 426 µs. Retaining both buffers across evaluations changed the median total by less than 1 µs for either layout. Most of the gap occurred inside forward evaluation. Pruning alone reversed the ordering. The [phase timings](phases.csv) do not isolate instruction dependencies, branch prediction or memory accesses within those loops. The instrumented worker uses one fixed plan per process and its buffer retention is diagnostic only.

## Implementation and checks

The [compiler](../../../../crates/quantsim_core/src/core/pauli_response/contract.rs) caches a recent sum or product per slot during construction. It checks the operator and both operand indices in order before sharing. A collision can miss a reuse opportunity and cannot change the formula. The temporary cache occupies 16 KiB and is released before compaction. A backward reachability pass marks the output and its ancestors. A forward pass remaps the surviving operations in place, using one temporary index per node. Both passes are linear in the size of the built plan. The number of table visits charged during planning is unchanged. The transformation applies to any successful contraction in the opt-in Pauli response solver. Enumeration, state evolution, sampling and editor dispatch are untouched.

The initial probe compared full interning of live operations using a map with a bounded cache. The final comparison isolates the two changes retained in Rust. Sharing preserves the order of operands within each forward expression. It can change the rounding of gradients when several uses contribute to the same intermediate. All 20 accepted layouts had bit-identical observables to the baseline across four bindings. The largest absolute gradient change from baseline was 8.89 × 10⁻¹⁶. Compared with the independent [computational basis](../boundary/README.md) and [local operator](../temporal/README.md) references the largest absolute errors were 2.23 × 10⁻¹⁵ for the value and 1.16 × 10⁻¹⁴ for a gradient component. These are binary64 checks over the tested bindings. A Rust test forces a cache collision and checks both derivative contributions from a shared product at zero and nonzero angles.

One further possibility is to determine the numerical domain of the live operations. The initial dependency profile on both 311 layouts found only real constants among the reachable leaves. Addition and multiplication preserve this property at every binding. Profiling across other workloads can tell us whether a real arithmetic path would benefit enough plans to justify its cost.

## Replay

Use three separate copies of the same development tree, each with its own Cargo target directory. Apply [base.patch](base.patch) or [live.patch](live.patch) at the root for the original and prune-only variants respectively. For the phase profile apply instrument.patch on top of base.patch in a fourth copy. Build each using the [parent instructions](../README.md), with worker directories named base, live, shared, and instrument. From the parent benchmark directory run

```sh
python tape.py /tmp/base/worker /tmp/live/worker /tmp/shared/worker > /tmp/trials.csv
python tape.py phases /tmp/instrument/worker > /tmp/phases.csv
python ../maxcut/check_wasm.py pauli_response
```

The [phase experiment](../hermitian/README.md) tests the real arithmetic hypothesis on mixed rotations. To restore the complex compiler used here, apply its [baseline patch](../hermitian/base.patch) before applying the patches above.
