# How many internal bits must stay visible between local sums?

2026-12-05 · Follow-up to the [before-mixing bridge](FACTOR.md). A controlled phase between two predecessor bits can prevent a product of independent sums. Keep a small subset of bits available to both sides. For each assignment of these bits the remaining local sums can separate. Quantsim now prepares those sums as tables and adds the products over the remaining assignments. The implementation uses the existing path evaluator and its batch budgets.

## Exact rearrangement

Partition the internal bits into retained bits z and disjoint groups uⱼ. Each factor involving an eliminated bit belongs to exactly one group. For output y, collect the factors for that group into Fⱼ(y,z,uⱼ) and the remaining factors into G(y,z). The amplitude is

`sum_z G(y,z) product_j [sum_{u_j} F_j(y,z,u_j)]`.

Distributing the product recovers every assignment in the original path sum once. The outer sum is coherent, so complex phases can interfere. The earlier factorization is the case with zero retained bits. Each local table is indexed by a basis of parities on the joint coordinates (y,z). For a query, its index is the XOR of the projection of y and the projection of z. This lets the existing evaluator share the output projection across all assignments of z. The rearrangement is algebraically exact. Binary64 rounding can change with multiplication and summation order.

## Selection and limits

First try the previous complete factorization. If its component layout does not fit, build the dependency graph of internal bits after fixing the input constraints. Visit bits in order of increasing number of neighbors, breaking ties by bit position. Tentatively eliminate a bit and merge the previously eliminated components it touches. Accept the merge when the new component has at most six eliminated bits and its external parities have rank at most eight. Remaining variables count as external coordinates during this test. This is a greedy search with no optimality guarantee. It can reject a useful elimination order or leave extra bits. It runs only after the previous layout fails structurally, without searching alternatives for a layout that exceeds the preparation budget alone.

Require at least two bits eliminated and at most six retained. The previous limits on initial variables, request count, repeat handling and table preparation remain. Preparation visits at most 32,768 local assignments and at most four times the requested batch size. The existing evaluator checks the residual work, with at most 1,048,576 candidate contributions after admission and at most 16,384 temporary weights per chunk. The grouped visit estimate now includes compiled tables when extending the relative allowance. No sampling or snapshot behavior changed. A profitable local layout can still lose admission on the residual work check.

## Matched tests

The [reused before-mixing panel](partial_development.csv) switched all 36 before-mixing cells, with a median 5.02× speedup. A [shape screen](partial_screen.csv) tested one link, a chain, a star, a clique, a clique with a second port on each group, and a scramble interleaved with the mixing gates. The [fresh panel](partial_confirm.csv) used seeds 1391–1393, widths 15, 16, 18 and 20 with three, two, six and five groups respectively. Each shape has 512 requests and a larger batch of up to 65,536 unique addresses. Both builds ran in shuffled order, three fresh processes per cell and version. Values below are medians of the per-seed medians at 20 wires with five groups, ten internal bits and 65,536 outputs. Residual counts come from a [separate instrumented run](partial_trace.csv) with the same route in every cell.

| Pre-mixing links | Retained bits | Assignments per output | Previous ms | Current ms | Peak RSS MiB, previous / current |
|---|---:|---:|---:|---:|---:|
| Star | 1 | 2 | 25.169 | 2.057 | 25.34 / 8.19 |
| Chain | 2 | 4 | 25.809 | 2.935 | 25.34 / 8.16 |
| Clique | 4 | 16 | 27.434 | 10.797 | 25.36 / 8.09 |
| Two-port clique | Fallback | — | 29.143 | 28.185 | 25.39 / 25.36 |
| One link | 0 | 1 | 1.066 | 1.091 | 8.09 / 8.16 |

The star, chain and clique needed 544, 576 and 1,152 local assignments to prepare their tables. The one-link case already fit the previous complete factorization. All 83 of the 144 cells switching to partial summation improved, with a median gain of 3.23× and a minimum of 1.28×. The median previous/current ratio on the 61 unchanged routes was 0.997, with a minimum of 0.799 on an individual seed. Setup overhead and timing variation matter. The interleaved shape switched in two of the three 20-wire large-batch cases. In one seed a candidate layout left five bits and exceeded the residual budget for the full batch. Every value was checked against a full Qulacs state. Maximum absolute complex error on the new route was 8.63 × 10⁻¹⁷. The [earlier crossover panel](partial_cross.csv) supplied a separate transfer check on mixed affine and phase circuits with scattered or late gates. Of its 184 cells, 62 changed and all improved, with a median gain of 2.84×. These are synthetic cases on one host.

## Wider chain and separate oracle

The [wide panel](partial_wide.csv) links six-wire groups by controlled phases before mixing, then applies a global affine scramble and a final phase. The oracle projects the first bit of each local Qulacs state onto zero or one without normalization and applies the local mixing gates to both branches. For an address before scrambling let a and b denote the two branch amplitudes in the next group. Carry two complex partial sums L and R according to the previous group's bridge bit. For link phase h the recurrence is (L,R) ← (a(L+R), b(L+hR)). Initialize from the first group and finish with L+R. This sums all branch choices, including the link phase exactly when both bits are one. Propagate the address and final phase forward. This reference uses the chain geometry and never constructs the native parity tables. It also agrees with full Qulacs at 12 and 18 wires. At larger widths the reference uses six-wire states and the recurrence only.

Half the query addresses are uniform in the local groups and half are drawn using local branch weights. These are lookup proposals, independent of the true joint output distribution. A separate untimed worker records the layout and stops before the compact fallback above 20 wires. All wide cases beyond 20 wires passed the preflight and ran through the production batch API. No old-version wide runtime is claimed. Times and RSS are medians over seeds 1411–1412 and three processes per seed, for 65,536 requests.

| Wires | Gates | Internal → retained bits | Preparation assignments | Current ms | Peak RSS MiB | Largest relative L2 |
|---:|---:|---:|---:|---:|---:|---:|
| 18 | 225 | 6 → 1 | 1,152 | 1.584 | 8.06 | 7.48 × 10⁻¹⁶ |
| 24 | 300 | 8 → 2 | 1,280 | 2.571 | 8.55 | 1.15 × 10⁻¹⁵ |
| 36 | 450 | 12 → 3 | 2,432 | 5.365 | 8.81 | 1.40 × 10⁻¹⁵ |
| 48 | 600 | 16 → 4 | 3,584 | 13.146 | 9.15 | 1.51 × 10⁻¹⁵ |

The relative L2 error divides the norm of the complex error batch by the norm of its reference. At 48 wires the largest relative error of an individual nonzero amplitude in this batch was 3.55 × 10⁻¹³ or less. The remaining sixteen assignments per output explain why the method still scales more steeply than the earlier after-mixing example. A natural next test is a contraction over the retained variables that uses their own dependency graph. The two-state oracle demonstrates the opportunity on chains. A general implementation would need to identify a useful contraction order from factors without being told the chain geometry.

## Reproduction

Follow [the factor experiment](FACTOR.md) for environment, worker builds and timing boundaries. Apply disable_partial.patch in a disposable copy for OLD. Build NEW from current sources. Run python build_trace.py with an absolute output directory in the current copy for TRACE. That script injects diagnostics into a temporary copy only. FORCE is the earlier benchmark worker described in CROSSOVER.md. The named variables below refer to absolute worker paths. The two auto timings include planning and retrieval, excluding startup, parsing and serialization. Peak RSS covers the process.

```sh
python factor_panel.py "$OLD" "$NEW" confirm > partial_development.csv
python separator_panel.py "$OLD" "$NEW" screen > partial_screen.csv
python separator_panel.py "$OLD" "$NEW" confirm > partial_confirm.csv
python separator_trace.py "$TRACE" > partial_trace.csv
python separator_wide.py "$TRACE" "$NEW" > partial_wide.csv
python crossover.py "$FORCE" final "$OLD" "$NEW" > partial_cross.csv
python validate_separator.py
python summarize_factor.py partial_confirm.csv PartialPaths
```

The final native release suite passed 593 tests including documentation tests with quadratic-stabilizer-index enabled. The WebAssembly library passed its compile check. Focused tests compare all 4,096 addresses of a coupled 12-wire circuit in four batches against forward evolution, including a Toffoli variant, complex phases and repeated requests. Additional checks reject a mutually coupled 16-bit layout and verify that the original evaluator still declines an over-cap batch while partial summation brings the same request within the cap. No browser performance test or dedicated sampling comparison was run.

The [frontier contraction experiment](FRONTIER.md) tests the dependency graph of the retained bits. To reproduce this earlier panel, first apply disable_frontier.patch in all disposable copies.
