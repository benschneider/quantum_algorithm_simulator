# Work through a wide layer in smaller pieces

5 December 2026 · Quantsim 0.4.5 development checkout based on d845f84 · macOS arm64 · Rust 1.99.1 · one native worker

The [earlier experiment](../reachable/README.md) left twenty circuits unfinished. Thirteen could finish if we raised the temporary storage limit. The other seven also exhausted the work budget. We recovered **all thirteen** while retaining the original limit on stored entries and one shared budget for the work. Coverage on the earlier 101 layouts rose from 81 to **94**. We checked that the 81 original successes kept identical plan sizes, values and derivatives at all four bindings.

Think of a calculation with thousands of possible histories. We can set some aside, take a smaller group through the difficult steps, and add its contribution to the answer. If at some later step every history has the same continuation, we can combine the groups there and do the rest just once. This distinction mattered on a 149-wire circuit with three difficult regions. Processing it in sections fit the budget. Taking each group all the way to the end exhausted the budget.

## Comparisons

| Successful plans | Earlier sweep | Depth first | Cached continuations | Batch to the end | Batch to a cut with no live coordinates |
|---|---:|---:|---:|---:|---:|
| 20 prior refusals | 0 | 10 | 13 | 13 | 13 |
| 48 fresh mixed circuits | 28 | 35 | 42 | 39 | 39 |
| 4 layouts with separate difficult regions or extra wires | 0 | 0 | 2 | 1 | 3 |
| 3 layouts with a shared control | 1 | 1 | 1 | 1 | 1 |

The fresh set uses 6–12 wires, 30–45 signed rotations about Pauli strings, random Clifford gates and four shared parameters. We generated it after the initial traversal probes on the 20 refusals. The depth-first version follows individual paths after overflow. The cache version computes suffixes independently of the prefix weight, caching a continuation by position and exact key after a coordinate expires. It has 8,192 slots with equality checks, replacing entries on collision. Its work counts transitions on cache misses, additions for sibling results, and two operations per surviving prefix to combine its result. These controls allocate trigonometric nodes upfront. The final implementation creates them on first use, preserving the node order of the earlier sweep when no split is required.

| Median over the same 13 recovered circuits | Cached continuations | Batches ending at a cut |
|---|---:|---:|
| Build ms | 14.03 | 10.84 |
| Evaluation and four derivatives µs | 132.27 | 100.02 |
| Saved operations | 25,727 | 23,707 |
| Peak process RSS MiB | 7.48 | 10.31 |

We kept batching in the [opt-in Rust planner](../../../../crates/quantsim_core/src/core/pauli_response/contract/reachable.rs). It reuses the existing sweep and avoids a separate cache of continuation states. The cached version has a real advantage in memory and coverage on the fresh mixed cases. It alone recovers seeds 9105, 9117 and 9133, where batching reaches its work limit after starting 416, 332 and 155 small chunks. Sorting the prefixes by their coordinate keys before splitting left coverage at 39/48 in a disposable probe. A useful next experiment would combine the chunks at a narrow cut carrying a few bits. That would preserve distinctions needed by a shared control and allow later operations to run once per distinct key.

## Storage and exactness

The compiler works on symbolic factors for a single Pauli expectation and its derivatives. It runs after the earlier table methods decline and enumeration is too large. Each step introduces at most one binary coordinate. If it introduces one, every current key has one child and the anticommuting keys each have a second. The compiler counts those extra children when the layer might overflow. Thus it can switch before allocating the next layer. Successful unsplit sweeps retain their arithmetic order.

On overflow the compiler freezes the input layer with at most 16,384 entries and releases its output buffer. It processes disjoint slices of the input using two buffers of at most 8,192 entries each, reusing both across slices. The total allowance of 32,768 entry slots matches the two original buffers. For a single prefix the number of possible descendants at a step, after prior merges and before that step's merge, is bounded by two raised to the number of newly introduced coordinates still live there, including the current choice. Coordinates already present in the frozen prefix are fixed. We size the slice using the maximum such count before the next cut with no live coordinates. When the bound exceeds 8,192, we try one prefix and enforce the limit against actual emissions. An overflowing slice declines. Splits do not nest.

The transition is linear in the incoming symbolic weights. Evolving the sum of disjoint slices therefore gives the sum of their evolutions. At a cut with no live coordinate the only possible key is the constant. Summing the batch outputs there preserves the correlation encoded by every earlier choice, and no later factor asks about those choices. The global phase, shared parameter slots and signed rotation weights are preserved. No value at a particular angle determines eligibility. All slices and segments share one 524,288 budget for attempted transitions, merges and batch additions. The extra scans to count child entries, basis construction, sorting and prior failed planners are outside this counter. The [diagnostic](profile.csv) records the scan count separately, along with charged work and peak combined vector capacity. Capacity is measured at layer boundaries and excludes the saved tape, factor metadata and allocator overhead. The limit is on entries, with process RSS measured separately.

For seed 7251 the earlier larger-buffer probe emitted **54,478 entries** in one layer. The bounded version used 45 batches with 371,945 charged operations and 11,337 extra checks. Its plan built in 18.66 ms, reused in 183.31 µs and peaked at 12.47 MiB RSS. For the seven remaining prior refusals, median time to decline rose from 5.78 to 18.42 ms and peak RSS from 6.77 to 12.97 MiB. These cases have no numerical result. Dense simulation remains practical at these small widths.

The 149-wire control contains three interleaved copies of seed 7206 on disjoint groups of seven wires and 128 additional wires with a pair of X rotations each. It has 349 rotations and 200 free bits. The planner split three times into twelve chunks in total, charging 451,956 operations. Build took 35.55 ms, reuse took 340.79 µs and peak RSS was 17.30 MiB. A fourth copy exceeded the work cap. A shared control prevents a cut from closing between blocks, and two or three controlled copies still exceed the available storage within a single slice. These structured products test traversal through repeated difficult regions. They have independent efficient solutions.

## Verification and replay

The [timed trials](trials.csv) contain five fresh processes per case and method, with rotating method order. Each cycles through four bindings four times. Reuse excludes the first cycle, includes all four derivatives, and is reported as a median of process medians. The comparison across thirteen reports the median of those per-case statistics. The references use dense state evolution and its tangent vectors, the product rule for independent blocks, and the average over the two control sectors for the shared control. Maximum absolute errors across accepted cases in the final implementation were 4.78 × 10⁻¹⁵ for a value and 1.14 × 10⁻¹⁴ for a derivative. The Rust regression compares a seven-wire circuit that requires a split with dense evolution and individual parameter shifts, including zero angles. Sampling, state amplitudes and general editor dispatch are unchanged.

Use separate copies and Cargo target directories with the [parent build instructions](../README.md). The batch worker uses the current source. In each other copy apply the corresponding [base](base.patch), [depth-first](dfs.patch), [cache](memo.patch), [batch-to-end](plain.patch), or [profile](profile.patch) patch. The profile uses a separate executable and is outside the timings. From the parent directory run

```sh
python batches.py /tmp/base/worker /tmp/dfs/worker /tmp/memo/worker /tmp/plain/worker /tmp/batch/worker > /tmp/trials.csv
python batches.py profile /tmp/profile/worker > /tmp/profile.csv
python ../maxcut/check_wasm.py pauli_response
```

The [intermediate join experiment](../joins/README.md) tests carrying live coordinates across a batch boundary. To replay the results here, apply its [baseline patch](../joins/base.patch) first.
