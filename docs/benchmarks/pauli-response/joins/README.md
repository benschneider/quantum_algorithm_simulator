# Rejoin histories while a few choices still matter

5 December 2026 · Quantsim 0.4.5 development checkout based on d845f84 · macOS arm64 · Rust 1.99.1 · one native worker

The [previous planner](../batches/README.md) split a wide calculation into batches and added their answers once all earlier choices had expired. A shared control could postpone that point until the end. **If one bit still matters, keep two sums.** If three bits still matter, keep up to eight. Each sum combines the signed contributions that give the same inputs to all later factors. This lets the next part of the calculation run once per surviving key and preserves correlations across the cut.

## What changed in practice

| Successful plans | Rejoin with no bits left | Allow one bit | Allow any cut fitting one layer |
|---|---:|---:|---:|
| Earlier 20 refusals from the unbatched sweep | 13/20 | 13/20 | 13/20 |
| Earlier random mixed circuits | 39/48 | 39/48 | 41/48 |
| Separate difficult regions | 3/4 | 3/4 | 3/4 |
| Repeated blocks with one control | 1/3 | 2/3 | 2/3 |
| Fresh random mixed circuits | 25/32 | 25/32 | 26/32 |
| Fresh distinct blocks with 1–3 controls | 9/18 | 12/18 | 18/18 |
| Total | 90/125 | 94/125 | 103/125 |

The first four rows use the previous suite. We tested 1, 8, 13 and 14 live bits in preliminary probes. A one-bit join recovered two copies of the controlled block. Wider joins also helped a mixed circuit. The final width follows from the existing allowance of 16,384 entries in a layer. The last two rows were generated after selecting the rule. The fresh mixed circuits use 6–12 wires and 32–45 rotations with random Pauli axes and interleaved Clifford gates. The 18 controlled layouts use two seeds, each with 2, 5 or 12 distinct seven-wire blocks and 1, 2 or 3 shared controls. One block has 34 pulses and is placed last in the authored circuit. The other blocks have 17 pulses each and are randomly interleaved. Each block ends with the inverse of its Clifford sequence. The control mask varies by block and parameter slot. These are related layouts. All nine newly recovered controlled cases belong to seed 11003. Seed 12007 already fit.

| Newly recovered case | Qubits | Free coordinates | Build ms | Reuse µs | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|
| Two copies with one control | 15 | 47 | 21.31 | 263.67 | 17.42 |
| Random mixed, seed 9105 | 7 | 35 | 26.93 | 611.67 | 12.66 |
| Twelve different blocks, three controls | 87 | 102 | 17.27 | 346.35 | 15.91 |

The [measurements](trials.csv) use three fresh processes per case and method, rotating the order. Each evaluates four bindings four times, including zero, small and larger angles. Reuse is the median after the first cycle for the observable and all four derivatives. The table reports medians across processes. RSS is the native worker peak. The 87-wire case used one split into 23 batches and joined at a cut with 13 live coordinates. Those coordinates describe dependencies of the internal calculation, including choices within a block. The independent reference conditions on the eight physical control sectors, computes the product of the block responses in each sector and then averages. Every block sees the same sector when forming a product.

**The gain here is coverage.** Across the 35 previously accepted cases that use batching, the median per-case ratios (new over previous) were 1.077 for planning time, 0.975 for repeated evaluation time and 1.034 for peak RSS. Earlier joins add work to some builds. All 22 remaining refusals hit the cumulative work limit. Their median time to decline rose from 17.48 to 19.33 ms. The experiment keeps the regular simulator and its dense fallback separate. At seven qubits, full-state evolution is readily feasible.

## The rule and its limits

On overflow the [Rust planner](../../../../crates/quantsim_core/src/core/pauli_response/contract/reachable.rs) identifies the earliest later cut where all possible keys fit in one ordinary layer. The keys record introduced coordinates needed by future selection, commutation or phase factors. With b live bits the table has 2ᵇ slots, so a layer of 16,384 allows at most 14 bits. There is always a final cut with zero live bits. The same rule applies to both random and controlled circuits. It inspects the factors derived from the circuit. Physical controls require no special recognition.

For a given continuation key x, let wᵢ(x) be the partial weight of batch i and let F(x) be the remaining calculation. The complete sum is Σᵢ Σₓ wᵢ(x)F(x) = Σₓ (Σᵢ wᵢ(x))F(x). A coordinate disappears only after its last use, making F identical for all prefixes in a slot. The table stores symbolic arithmetic references with phases. The identity holds for every parameter binding, so differentiating the saved formula retains every gradient contribution, including terms that vanish at one angle. In the zero-bit case the table has one sum. With one bit, combining its two slots prematurely would lose the correlation.

The input layer is frozen and its output buffer released. From that buffer's byte allowance the planner reserves 2ᵇ arithmetic references for the join and divides the remainder between two smaller working layers. It processes disjoint slices through the selected cut, accumulates contributions by key, releases the working layers, then rebuilds the sparse layer from occupied slots. Splits never nest. The [profile](profile.csv) measured at most **2,359,296 bytes (2.25 MiB)** of combined payload capacity for the layer vectors and join table on this 64-bit machine. This equals the previous two-layer allowance. The coordinate list, step metadata, saved arithmetic, allocator overhead and circuit are outside this payload count and contribute to process RSS.

One allowance of 524,288 counts candidate transitions, merges and one unit per batch. First writes to empty slots use assignment. Merges into occupied slots require symbolic addition. Index calculation, sorting, scans and empty-slot initialization take time outside the work counter. The [stricter diagnostic](strict.csv) also charges every first write. It recovers 12 of the 13 newly accepted cases. Seed 9117 alone exceeds this stricter budget, with 157,046 first writes and only 20 cross-batch additions in the ordinary profile. It is worth measuring how often a join spans a single rotation. Directly streaming children into the table at those cuts could reduce temporary copies and sorting.

## Verification and replay

To replay this snapshot from the lifetime experiment, first apply its [reverse patch](../slots/base.patch).

Every accepted result was checked against independent dense values and tangent states or the sector and product references above. Maximum absolute errors were 1.83 × 10⁻¹⁴ for the value and 2.96 × 10⁻¹⁴ for a derivative. All 90 baseline successes remained accepted. The [direct comparison](deltas.csv) found 57 with bit-identical values and gradients across all four bindings. The largest absolute change in a value or derivative was 2.23 × 10⁻¹⁶ from regrouping sums. There is no truncation. Coverage preservation is empirical on this suite. A new ordering can change work on other inputs. The Rust regression checks both authored orders of two controlled seven-wire blocks against individual shifts in the two control sectors. The change is limited to the opt-in Pauli expectation and gradient API.

Use separate copies and Cargo target directories with the [parent worker build instructions](../README.md). Build final from the current tree. For comparison apply [base.patch](base.patch) or [one.patch](one.patch) at the root. The profile build applies [profile.patch](profile.patch) to the current source, and the strict profile applies [strict.patch](strict.patch) on top. From the parent benchmark directory run

```sh
python joins.py /tmp/base/worker /tmp/one/worker /tmp/final/worker > /tmp/trials.csv
python joins.py profile /tmp/profile/worker > /tmp/profile.csv
python joins.py profile /tmp/strict/worker > /tmp/strict.csv
python joins.py deltas /tmp/base/worker /tmp/final/worker > /tmp/deltas.csv
python ../maxcut/check_wasm.py pauli_response
```
