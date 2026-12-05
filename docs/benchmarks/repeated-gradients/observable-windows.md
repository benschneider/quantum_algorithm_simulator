# Observable windows for independent Ising gradients

On a 512-wire chain with all 1,536 Ry angles nonzero, local dense adjoints computed the energy and every gradient in 3.55 ms and 2.34 MiB peak RSS. The production MPS reverse plan used 23.04 ms and 31.48 MiB. Its existing active-wire path remained much faster on the one-active-wire control.

| Nonzero Ry | Active wires and placement | Production, ms | One center per window, ms | Two centers per window, ms | Peak RSS, MiB, production / one center |
|---:|---|---:|---:|---:|---:|
| 3 | 1 | 0.047 | 3.508 | 4.084 | 4.41 / 2.33 |
| 12 | 12 adjacent | 22.642 | 3.523 | 4.192 | 31.53 / 2.34 |
| 12 | 12 spread | 22.449 | 3.423 | 4.113 | 31.52 / 2.34 |
| 1,536 | All 512 | 23.043 | 3.555 | 4.129 | 31.48 / 2.34 |

Each entry reports the median of ten fresh single-threaded processes after one warm-up. Peak RSS is the largest whole-process reading across those ten runs. An energy and its complete gradient are recomputed each time. With plan construction included and no warm-up, the fully active point took 23.789 ms with the production plan and 3.499 ms with one-center windows. The one-wire control took 0.885 ms and 3.501 ms respectively. Both first-call clocks exclude process startup, input parsing and generating the fixed phase coefficients. [Raw timings, RSS and errors](observable-window-trials.csv)

## What each window computes

The fixture starts in the all-zero state. Each of three layers applies independent Ry rotations, fixed single-wire phase gates and a commuting layer of nearest-neighbor CZ gates on an open chain. One center owns its weighted X term and its ZZ term on the edge to the right, where present. Backwards through a CZ layer, X can acquire Z on its two neighbors. Those new Z factors commute through the rest of the same layer. ZZ commutes through the final CZ layer entirely. Local rotations then mix Pauli components on the existing support. Across all three layers the two terms at a center fit inside seven wires. Two adjacent centers fit inside eight, doubling the maximum local state size.

The prototype compiles these windows for this gate schedule. It prepares a dense local ket, differentiates the normalized local energy, and maps contributions from overlapping windows back to the original 1,536 parameter slots. It evaluates derivatives at zero angles as well. The benchmark extends the earlier tied-angle window experiment to independent slots. Automatic support propagation and dispatch for other gate sets, depths, graphs and observables remain future work. [Earlier VQE windows](../vqe-window-cones.md) · [Prototype](observable_windows.rs)

## Agreement and replay

All four 512-wire energies and all 6,144 gradient components per method were checked against a 60-digit dense adjoint evaluated in conservative windows of up to eight wires. These wide reference and prototype calculations share the causal-locality assumption. A separate eight-wire dense-input control checked the local reference against the full 256-amplitude register and compared every worker's outputs with that reference. The maximum gradient error over the four wide points was 1.31e−15 with one-center windows, 1.69e−15 with two-center windows and 1.17e−13 with the production plan. On the fully active point, absolute energy error was 2.77e−15 with one center and 5.51e−16 with the production plan.

Run from the repository root with the locked Rust dependencies, NumPy and mpmath available locally.

```sh
python3 docs/benchmarks/repeated-gradients/observable_windows.py /tmp/qs-observable-windows
```
