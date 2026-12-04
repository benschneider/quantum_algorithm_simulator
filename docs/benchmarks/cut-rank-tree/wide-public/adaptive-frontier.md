# Memory-bounded frontier admission for graph phases

December 4, 2026. The 6 × 10 grid and its dense complement both completed six amplitude queries in under 1 ms with peak process RSS at or below 4.14 MiB in either wire order. Each circuit has 160 interacting qubits. Its 60 grid vertices are joined to 100 exterior vertices. The ordinary grid has 7,014 gates and the complemented grid has 8,576. All workers ran with the same 256 MiB memory guard.

| Circuit | Wire order | Previous lookup | New lookup ms | New peak RSS MiB | Maximum relative amplitude error |
|---|---|---:|---:|---:|---:|
| 6 × 10 grid | Logical | Heap guard | 0.849 | 3.91 | 2.05 × 10⁻¹⁶ |
| 6 × 10 grid | Shuffled | Heap guard | 0.856 | 3.89 | 2.05 × 10⁻¹⁶ |
| Dense complement | Logical | RSS guard | 0.904 | 4.14 | 4.99 × 10⁻¹⁷ |
| Dense complement | Shuffled | RSS guard | 0.971 | 4.08 | 4.99 × 10⁻¹⁷ |

The previous planner stopped at five live boundary wires. In both layouts the grid sweep reaches six, with 2,743 incoming boundary assignments summed over its 60 layers. For the dense complement the planner sweeps the missing edges and accounts for the remaining sign with total selected parity. The six-wire boundary has 64 assignments. Its two rolling tables, each with two parities and four i128 coefficients per assignment, require 16 KiB at that boundary. The new planner prices that working storage, including larger coefficient storage for long regions, against a 4 MiB scratch limit. Two bit masks describe each layer's routing. The grouped-work comparison still charges the number of queries and the sizes of the layers. Peak RSS in the table measures the entire worker, including the circuit. [Implementation](../../../../crates/quantsim_core/src/core/compact/cut_tree/frontier.rs)

## Matched sweep and controls

The same 66 fixtures as the previous sweep improved from 60 to 64 completions, including all four former grid stops. Both orders of the 64-vertex random core still reached the allocation guard. All 60 prior successful baseline output digests reproduced. On the new build, 58 retained the previous route and returned byte-identical output. The two 17-vertex random cases moved from compact evolution to the tree and matched the independent exact reference within 2.10 × 10⁻¹⁶ relative error. The largest relative complex error over all tree results was 5.67 × 10⁻¹⁶ on a subnormal result from the 2,048-wire ring. [660 process measurements](adaptive-frontier.csv) · [Original sweep and oracle](frontier.md)

| Shuffled control | Previous ms | New ms | Previous / new peak MiB |
|---|---:|---:|---:|
| 5 × 10 grid | 0.772 | 0.781 | 3.80 / 3.78 |
| Complement of 5 × 10 grid | 0.830 | 0.796 | 3.94 / 3.95 |
| Dense 17-vertex random core | 81.874 | 0.358 | 19.14 / 2.94 |
| 2,048-wire star | 1.923 | 1.905 | 5.11 / 5.08 |
| 2,048-wire ring | 17.542 | 17.439 | 5.80 / 5.83 |

Two previously admitted logical-order hierarchies varied by 8–11% in the five-trial sweep. With 15 fresh pairs per width, medians were 1.499 / 1.526 ms at 256 wires and 4.836 / 4.873 ms at 512. [Repeated hierarchy controls](adaptive-frontier-hierarchy.csv)

The original manifest included 18 archive workloads in only one wire order. The supplement runs the missing layouts and two further topologies in both orders. Together the two manifests cover 44 workloads, each in logical and shuffled order. A 10 × 10 grid joined to 60 exterior wires took 4.200 / 3.880 ms (logical / shuffled) with 4.27 / 4.20 MiB peak RSS. Its dense complement took 4.468 / 4.248 ms with 4.78 / 4.78 MiB. All four passed the independent amplitude check and previously hit a guard. [Supplemental 220 process measurements](adaptive-frontier-supplement.csv)

## Verification and replay

Each timing is the median of five fresh one-worker native processes on Apple M1 Max, alternating before/after order. The timer covers public solver selection and six requested amplitudes. RSS includes loading. Both builds received identical gates and addresses. The independent linear transfer sums four integer coefficient components in the known logical order, then converts to a complex value. The archived cases use their existing independent evaluators. The guard stops on the 64-vertex random graph return no amplitudes. The two grid layouts and the two complement layouts each returned the same amplitude bytes after permuting their queries with their gates. [Harness](frontier_trials.py)

The amplitude sweep times indexed readout. The separate sampling checks cover the public sampling route and conditional readout on the fully measured grids. [Public seeded shots](grid-public-shots.md) · [Full-grid measurement checks](grid-marginals.md)

Use the existing guarded worker builder against the code before and after the frontier change. Measured SHA-256 digests were `23bdac1d085944eb9bc061d4b2428310bb76079f779c40d1a0cb6310afe83ce2` (before) and `1fda7868120e272c83859e2464d249edc9356844267f3a34cc2f5eacd7a3bbcb` (after).

```sh
cd docs/benchmarks/cut-rank-tree/wide-public
python3 frontier_trials.py /tmp/wide-before/worker /tmp/wide-after/worker /tmp/adaptive-frontier.csv --regression --adaptive --repeats 5
python3 frontier_trials.py /tmp/wide-before/worker /tmp/wide-after/worker /tmp/adaptive-supplement.csv --supplemental --adaptive --repeats 5
python3 bench.py --before /tmp/wide-before/worker --after /tmp/wide-after/worker --output /tmp/hierarchies.csv --only 256:hierarchy:logical --only 512:hierarchy:logical --repeats 15
```
