# Combining a contraction with the sum that consumes it

December 5, 2026. In the [previous storage profile](../storage/README.md), 39% of forward entries fed a summation with one input. The [new plan](../../../../crates/quantsim_core/src/core/parity_network.rs) combines such a sum with the contraction that produces its input. It eliminates one intermediate table per pair. This is a structural rule for the opt-in parity solver. It requires no particular graph, gate angle or readout. Admission, the elimination order, the pins and production dispatch remain unchanged.

## Preserving the arithmetic

Walk the admitted schedule in producer order. When a bucket sums a bit from a single intermediate input, record the stride of that bit on the producer. Redirect subsequent references to the producer and compact the schedule. Leaf inputs, the scalar terminal product and a producer already paired with another sum are excluded. The original consumer ID map permits disjoint pairs anywhere in the tree, including when the two steps were separated in the schedule. An intermediate has exactly one consumer. Removing it saves its entire length in stored entries and that many input visits per traversal per assignment.

The [kernel](../../../../crates/quantsim_core/src/core/parity_network/product.rs) still visits producer assignments in their original order. Each two consecutive products are added to a complex zero in succession, exactly as when writing the intermediate. The resulting pair is added to the smaller output at the index obtained by deleting the indicated bit. For each destination, the two pair sums arrive in order of the removed bit, zero then one. In the reverse traversal the derivative of a sum broadcasts its incoming adjoint to both operands. Projecting the index gives the producer that adjoint directly, and its updates to each input retain their order. The four-state block needs one projection at its start. Both pairs share a destination when removing bit zero, and otherwise their destinations are adjacent. The general loop handles arbitrary input counts with the same rule.

A pilot with a boolean toggled at every joint assignment reduced memory but increased serial time from 1.38 to 2.02 seconds. Computing the parity of the assignment from its position within the block and specializing the loop on the presence of a paired sum removed that overhead. We retained the shared traversal for ordinary and paired steps. Pairing an entire chain at once would require preserving a larger tree of partial sums.

## Runtime and memory

Apple M1 Max, local 0.4.5 development builds on seed 311. Three fresh release processes per build and configuration, alternating build order, with two parameter settings per process. A separate reversed-binding run checks all local outputs at the second setting and is excluded from medians. One worker uses the serial workspace. Other rows include parallel compilation and memory-limited batch evaluation. Arena is the numerical allocation for the schedule, Next is the second evaluation of the cut and all derivatives, and Wall includes graph serialization, launch, extraction, planning, both evaluations, aggregation and reading the outputs. Peak RSS includes all resident worker memory. [Paired measurements](trials.csv).

| Wires | Layers | Workers | Allowance MiB | Arena MiB before / after | Next ms before / after | Wall ms before / after | Peak RSS MiB before / after |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | 5 | 1 | 32 | 19.86 / 17.18 | 1441.70 / 1385.31 | 5049.23 / 4966.02 | 88.98 / 87.08 |
| 4096 | 5 | 8 | 32 | 31.97 / 31.98 | 823.34 / 488.99 | 2148.33 / 1478.90 | 103.72 / 104.91 |
| 4096 | 5 | 8 | 64 | 63.85 / 63.84 | 354.54 / 274.55 | 1205.00 / 1037.99 | 135.58 / 136.33 |
| 4096 | 5 | 8 | 128 | 127.47 / 127.68 | 225.32 / 205.12 | 973.90 / 911.16 | 199.50 / 200.42 |
| 4096 | 5 | 8 | 256 | 158.88 / 137.40 | 202.48 / 196.46 | 907.46 / 903.06 | 230.84 / 210.20 |
| 128 | 4 | 1 | 32 | 19.37 / 14.83 | 388.37 / 378.06 | 927.38 / 906.73 | 34.33 / 30.22 |
| 128 | 4 | 8 | 32 | 31.91 / 31.84 | 169.77 / 110.86 | 382.07 / 261.01 | 48.05 / 48.47 |
| 128 | 4 | 8 | 128 | 126.41 / 118.66 | 69.43 / 53.48 | 188.22 / 153.92 | 142.84 / 135.09 |
| 4096 | 4 | 1 | 32 | 2.20 / 1.74 | 15.68 / 15.43 | 82.21 / 81.01 | 11.19 / 10.64 |
| 4096 | 4 | 8 | 32 | 17.57 / 13.95 | 2.15 / 2.57 | 43.64 / 43.51 | 27.92 / 24.44 |
| 4096 | 4 | 8 | 128 | 17.57 / 13.95 | 2.15 / 2.65 | 43.03 / 43.98 | 27.97 / 24.39 |

The [per-plan profile](profile.csv) confirms the earlier estimate. Pairing removes 48,426,180 of the 149,491,830 original forward entries across all 411 plans. These are cumulative counts, since workers reuse their storage. Input visits per traversal across all assignments fall from 835,476,505 to 771,839,093 (7.62%). The largest plan shrinks from 19.86 to 17.18 MiB. Plans exceeding 16 MiB fall from 47 to five. Their share of visits falls from 33.3% to 3.34%. Under a 32 MiB allowance at most one such plan fits at a time, so the smaller tables also give a concurrency benefit. Eight workers at 32 MiB improve from 823 to 489 ms per new binding (1.68×) and 2.15 to 1.48 s for two bindings end to end. One worker improves by about 4%. At 256 MiB the main benefit is lower peak RSS.

The 128-wire, four-layer control improves at both batch allowances. The much shorter 4,096-wire, four-layer batch shows a slowdown of 0.42–0.50 ms per reused evaluation with lower memory use. Its two-binding wall time changes by less than 1 ms. These are three-run measurements and the scheduler has little work per lane in this case.

## Coverage and correctness

The [planning survey](admission.csv) checks that assignment counts, scope widths and admission match the previous build on three 4,096-wire graphs and one 8,192-wire graph. Seed 311 at 4,096 wires has a complete result. Seeds 809 and 1259 still have two and six rejected edge terms. The other graphs in this survey are planning checks. In a disposable build we allowed more expensive candidate orders to reach compilation and applied the same forward entry and visit limits after accounting for pairing. This did not recover any of the eight terms. Another probe changed the limit to 32 MiB of actual numerical storage and allowed a 21-bit joint scope. It recovered one term of seed 1259. Further relaxing the work limit admitted both remaining terms of seed 809 and one more term of seed 1259. These were planning probes with different limits, excluded from the solver and the timing results. The search is heuristic. Its failure is not a lower bound on the complexity of these terms.

All 88 processes matched the [saved serial digests](../five/README.md) at both bindings, including every local value and derivative and both totals. This preserves the previous agreement with independent PyTorch autograd for all 411 representatives. The batch harness rechecks the mapping of all 1,938 keys to these representatives. The new [arithmetic regression](../../../../crates/quantsim_core/src/core/parity_network/product.rs) compares paired and separate contractions for every removed axis at five widths and eight input counts, including the general path, permuted and conditioned inputs, signed zeros and subnormals. It checks real and imaginary bits of the reduced outputs and all incoming factor derivatives. All 477 core tests with all features, 16 documentation tests and ten parity integration tests in WebAssembly passed. Clippy retains 18 existing warnings outside the parity solver.

## Replay

From the parent directory, build the worker with `python batch_sweep.py build /tmp/after`. In a disposable checkout apply [the reverse patch](baseline.patch) at the repository root and build the previous worker in /tmp/before. Apply this reverse patch first when replaying earlier experiments. With NumPy and cached Rust dependencies run the following from the parent directory.

```sh
python batch_sweep.py compare /tmp/before/worker /tmp/after/worker
python fusion_profile.py /tmp/before/worker /tmp/profile.csv
python check_wasm.py
```

The profile checks that each plan saves exactly one visit per removed entry per assignment, and that the numerical storage reduction matches those entries. Additional pairs deeper in unary chains would have diminishing returns. A different workload with more varied gates or parameters is a useful test of how far this general contraction rule transfers.

For the subsequent recovery of all eight terms with a caller-specified work allowance, see [the follow-up](../allowance/README.md). Its reverse patch restores the worker and library used here.
