# Grouped evolution across memory limits

December 5, 2026. The [two-leaf circuit](tensor-prefix.md#verification-and-an-independent-budget-issue) succeeded with 66 KiB, failed with 80 KiB and succeeded again with 96 KiB. The intermediate limit allowed the second split to replace a 64 KiB buffer with a smaller one. The final join then had to allocate a new 64 KiB buffer beside a live 32 KiB input. The 66 KiB run had retained its original buffer and expanded into it. With [recovery](../../../crates/quantsim_core/src/core/grouped/budget.rs), all five tested limits from 67,584 to 98,304 bytes succeed, and 67,583 still fails at the initial join.

## Storage decisions

Evolution starts with the caller's limit. A completed run returns immediately. When a join cannot fit, the solver can retry the prefix with a lower effective limit that forces an earlier split or join to reuse its input. Each attempt releases its state before the next begins. Exhausting the candidates returns the original gate error. The unbounded path and the internal MPS retry with its own ceiling keep their original policies.

For a deterministic prefix, consider the first allocation where a smaller successful budget would have behaved differently. Its requested peak T must exceed every previous fresh allocation peak, since the smaller budget paid for those. It must also allow reuse, since the smaller run succeeded. The solver records the highest such T and retries at T−1, covering the next distinct decision without stepping over a smaller successful budget. Successful splits and joins have the same logical outputs under either storage choice. A rejected join provides a lower bound from its output and all live logical inputs, allowing the largest participating input to be reused if a sufficiently large buffer has existed. The highest observed bound limits the search. This reasoning assumes successful physical allocations and identical logical evolution. It addresses the explicit grouped dense-buffer allowance, which excludes metadata, scratch, allocator overhead and readout.

## Cost at 22 qubits

Each cell gives median evolution time in ms / maximum process RSS in MiB over four runs, alternating build order. Each run starts a fresh process. Timing includes any retries and excludes circuit construction and export. RSS comes from wait4 on runs without export. The minimum allowance is 64 MiB + 64 KiB. [Raw samples](budget-boundary.csv) · [Fixture](budget_boundary.rs)

| Detached leaves | Workers | Build | Minimum | 80 MiB | 96 MiB |
|---:|---:|---|---:|---:|---:|
| 2 | 1 | before | 33.1 / 66.5 | rejected | 36.4 / 114.6 |
| 2 | 1 | after | 33.4 / 66.6 | 59.1 / 114.6 | 36.7 / 114.6 |
| 2 | 4 | before | 28.8 / 67.0 | rejected | 23.2 / 115.0 |
| 2 | 4 | after | 28.1 / 66.9 | 49.4 / 115.2 | 23.6 / 115.0 |
| 3 | 1 | before | 34.2 / 66.5 | rejected | 38.7 / 122.6 |
| 3 | 1 | after | 34.4 / 66.6 | 86.4 / 122.7 | 38.6 / 122.6 |
| 3 | 4 | before | 40.4 / 67.0 | rejected | 26.0 / 123.0 |
| 3 | 4 | after | 45.2 / 67.0 | 75.5 / 123.2 | 26.5 / 123.0 |

At 80 MiB the two-leaf case needs one replay and the three-leaf case needs two. There can be several full prefix evaluations when many allocations change policy. The four-worker three-leaf minimum also varied from 40.4 to 45.2 ms across builds despite taking the same single pass. The change repairs admission. A smaller allowance can still be faster and use less process memory. A future experiment could simulate allocation decisions from a record of successful joins and splits before repeating the gate arithmetic.

## Checks and replay

All 372 native core tests passed. New cases cover all 97 allocation boundaries from the minimum through the fresh rejoin on eight wires, successive retries on twelve wires, and a disjoint tree that needs the space released by a split. One byte below the required limit remains rejected. At 12 and 22 wires, 32 successful native exports across limits and worker counts matched the previous high-budget build by digest, covering 50,413,568 complex amplitudes and 8,192 seeded shots. A separate WebAssembly check compared bounded and unrestricted outputs in the same build at 12 and 18 wires with two and three leaves, five limits each. All 2,662,400 amplitudes matched bitwise and all 5,120 shots matched. The four undersized cases were rejected. Clippy reported 18 warnings outside the new budget module. See the independent [H₂ layout and worker recheck](../chemistry-readout/trial-sweep.md#layout-and-worker-recheck-after-grouped-memory-recovery).

Apply the [baseline patch](boundary-baseline.patch) in a separate copy of the measured checkout. In each copy, use the [native build command](rejoin-capacity.md#correctness-and-replay) with budget_boundary.rs as input and separate output directories. Run the [comparison](compare_boundary.py) with the resulting binaries.

```sh
python3 docs/benchmarks/dense-crossover/compare_boundary.py /tmp/before/worker /tmp/after/worker
```
