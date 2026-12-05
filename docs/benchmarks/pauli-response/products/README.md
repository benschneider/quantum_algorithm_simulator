# Share pairs of rotation weights across histories

5 December 2026 · Quantsim 0.4.5 development checkout based on d845f84 · macOS arm64 · Rust 1.99.1 · one native worker

The [previous schedule](../legality/README.md) eliminated impossible histories earlier and recovered eight plans. Its saved formulas cost more to evaluate. **If many histories multiply by the same two weights, compute the product of those weights once per binding.** The weights can belong to different parameters. What repeats is the pair of operations in the formula. Its value is recomputed when the angles change.

## Effect on the planner

| Median per-case ratio to the previous schedule | Build | Saved operations | Reuse | Build + 16 evaluations | Peak RSS |
|---|---:|---:|---:|---:|---:|
| Pair neighboring trig factors once | 1.028 | 0.741 | 0.635 | 0.957 | 1.000 |
| Pair general products in two passes | 1.069 | 0.698 | 0.646 | 0.978 | 0.987 |

All three methods accept the same 147 of 189 stress circuits. The [trials](trials.csv) rotate three methods through three processes each. Each process evaluates four bindings four times. Ratios compare medians within each circuit, then take the median across the 147 successes, or 143 with saved operations for the operation count. The more aggressive pass produces smaller formulas but costs more to build and gives no median time benefit over the simpler pass. The 87-wire shared-control case fell from 354 to 217 µs per reuse. The 157-wire case with 260 choices fell from 293 to 186 µs. Build time and RSS vary by circuit. We retained one pass limited to trigonometric pairs.

During [compaction](../../../../crates/quantsim_core/src/core/pauli_response/contract.rs), the reverse scan checks whether a multiplication has exactly one surviving consumer. If that consumer is another multiplication and the two right operands are sine or cosine leaves, the forward scan defers the inner multiplication. It emits x × (a × b) in place of (x × a) × b. A 16 KiB cache checks both operand IDs before reusing a pair. Collisions can miss a reuse. A shared inner product is kept. A skipped inner operation leaves space for the pair, so the compacted node count cannot grow. The rewrite runs after planning has succeeded and cannot change the work budget or acceptances. No leaf is compared by its numerical value. The derivative of a reused product receives every consumer's contribution even at zero. This is common subexpression elimination after reassociation.

The algebraic equality allows different floating-point rounding, including underflow for extreme inputs. Across the 147 accepted cases, maximum errors against dense tangent states or sector products were below 4.19 × 10⁻¹⁴ for an observable and 8.75 × 10⁻¹⁴ for a derivative. The largest [direct change](deltas.csv) against the previous schedule was below 1.07 × 10⁻¹⁴. Four cases were bit-identical across all bindings. A regression covers both a shared and a private inner product, late definition of the second factor, four independent parameters and a nonzero derivative at zero. Amplitude lookup and sampling are unchanged.

## Matched comparison with Qulacs

[Raw trials](long.csv) use six new seeded Clifford and Pauli-rotation circuits, with four tied parameters and again with one parameter per rotation. Every run computes the Z₀ expectation and every derivative at 128 different bindings including zero and a near-zero vector. The following are the independent-parameter rows. Times include one build and all 128 evaluations, excluding process startup, input file parsing and printing. Peak RSS includes the language runtime.

| Qubits | Rotations / parameters | Seed | Quantsim batch ms | Qulacs batch ms | Peak RSS MiB, Quantsim / Qulacs |
|---|---:|---:|---:|---:|---:|
| 8 | 34 | 23011 | 6.66 | 32.55 | 3.88 / 17.95 |
| 10 | 34 | 23013 | 3.99 | 92.69 | 3.48 / 17.80 |
| 12 | 34 | 23017 | 4.88 | 334.49 | 3.61 / 18.27 |
| 14 | 34 | 23021 | 2.53 | 1,312.40 | 2.58 / 20.44 |
| 7 | 42 | 23023 | 117.22 | 26.31 | 11.78 / 17.81 |
| 8 | 46 | 23029 | declined | 44.87 | — / 18.09 |

Quantsim builds an opt-in response plan from parsed Rust gates. Qulacs 0.6.14 builds one parametric circuit from tokenized input, sets parameters through the Python API, uses state evolution for the value and its native backpropagation for the gradient. This public API requires a separate value call. The driver converts the rotation sign convention and accumulates each scaled derivative into its parameter slot. OpenMP and numerical libraries use one thread. This is a comparison of those two workflows. Both can amortize setup, and the measured times include their respective API overheads. Three processes per method and case, with starting method rotated. The 14-wire case has a small enumerated response and bypasses the product rewrite. These are different seeds at each width. The shape of the result gives no scaling law. The 8-wire refusal applies to this specialized planner. Full-state simulation is feasible.

Qulacs was checked against dense tangent evolution on three bindings of each circuit. For the ten variants where the response planner succeeds, all 128 expectations and every gradient agree with Qulacs within 5.56 × 10⁻¹⁵. On the 12-wire independent case the previous schedule took 5.61 ms and the version before scheduling took 5.65 ms. The new version took 4.88 ms. The tied case took 4.75 ms. This benefit survives separating all parameter slots.

## Where this sits among other tools

The [8,192-wire echo](../temporal/README.md) is an example of a task where the full state would be expensive. The midpoint has 4,096 entangled pairs across the two register halves. In the [current rerun](wide.csv), the 705,486-gate case includes 496 noncommuting rotation pulses with eight shared controls. The planner takes 8.61 ms to build, 16.83 µs per subsequent global observable and eight derivatives, and 36.80 MiB peak process RSS. Five fresh processes, medians, 32 evaluations per process. The independent tensor calculation agrees within 9.33 × 10⁻¹⁵. The tensor reference uses the known construction of this family. Quantsim takes the serialized gates and observable. These results cover one global measurement. Exporting every amplitude is a separate problem.

[PauliPropagation.jl](https://sparqlesim.github.io/PauliPropagation.jl/stable/examples/PP-Surrogate/) already builds reusable symbolic graphs for Pauli expectations and [supports gradients](https://github.com/SparqleSim/PauliPropagation.jl). [LOWESA](https://arxiv.org/abs/2308.09109) studies reusable expectation landscapes, [symbolic propagation for training](https://arxiv.org/abs/2512.16674) studies gradients with controlled truncations, and [backpropagating Pauli propagation](https://arxiv.org/abs/2607.15184) studies gradients in sparse Pauli simulation. [Parametric ZX rewriting](https://arxiv.org/abs/2403.06777) also shares work across related simulation queries. [IBM's Pauli propagation tools](https://qiskit.github.io/pauli-prop/guides/simulate_noisy_expectation_values.html) include untruncated examples and noise support. Only Qulacs was timed directly in this study. The [previous release comparison](../../comparison-0.4.5/README.md) covers other tasks and engines on a different snapshot.

The promising distinction is the combination of solving the input-state constraints before expanding histories, choosing a short-lived basis, combining correlated histories under a bounded workload and reusing the differentiated formula. These measurements establish feasibility on specific circuits. They establish neither an exclusive capability nor priority for the individual ideas. A useful comparison would feed identical serialized echoes and mixed controls to a symbolic Pauli engine and a general tensor contraction engine, with equal memory and time allowances, first checking which can return all derivatives without truncation.

## Replay

Use the [parent build instructions](../README.md) with isolated build directories. Build final from current source. Apply [base.patch](base.patch) or [twice.patch](twice.patch) for the controls. For prior apply base.patch and then the scheduling experiment's base.patch. Use a separate Python with Qulacs 0.6.14. From the parent directory run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 QULACS_NUM_THREADS=1
python legality.py /tmp/base/worker /tmp/twice/worker /tmp/final/worker > /tmp/trials.csv
python legality.py deltas /tmp/base/worker /tmp/final/worker > /tmp/deltas.csv
python products.py /path/to/qulacs/python /tmp/prior/worker /tmp/base/worker /tmp/twice/worker /tmp/final/worker > /tmp/long.csv
python windows.py /tmp/base/worker /tmp/final/worker /tmp/reference.csv > /tmp/wide.csv
```

The windows driver labels the two builds original and temporal. The archived rerun labels them base and final.
