# Terminal basis permutations before amplitude solver selection

For a circuit ending in a basis permutation $P$, the amplitude at output address $y$ equals the prefix amplitude at $P^{-1}(y)$, including its complex phase. Quantsim recognizes complete trailing timesteps of built-in X, SWAP and CNOT gates, then selects a solver for the shorter prefix. The same Rust map serves the native amplitude API and the experimental block selector. [Public API example](../solver-selection.md#indexed-amplitudes-after-a-terminal-basis-permutation)

## Five mixed rounds on 22 qubits

Each fixture has 324 gates and ends with eleven CNOTs. The remapped routes process 313 gates and answer the same 256 scattered output queries. Times are median milliseconds over four fresh processes per route. The block and dense timings come from a rotating run order. The two native grouped columns come from a separate run alternating their order.

| Circuit seed | Native grouped, full | Native grouped, remapped | Blocks, full | Auto blocks, remapped | Dense, 8 workers | Dense time / remapped block time | Peak MiB, remapped blocks / dense |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 1,614 | 1,558 | 1,231 | 71 | 293 | 4.11× | 47.4 / 83.6 |
| 197 | 1,713 | 1,639 | 1,034 | 194 | 275 | 1.42× | 62.2 / 83.6 |
| 311 | 1,649 | 1,625 | 2,866 | 121 | 247 | 2.05× | 39.8 / 83.6 |

The one-worker Python/NumPy selector chose blocks on all twelve remapped trials. Moving the address permutation outside the network lets the planner contract a different graph. That reduced block lookup time by 5.3–23.8×, including planning and the call to the Rust mapper. The native one-worker grouped solver still evolves the connected group and saved 1.5–4.3%. Its paired full and remapped runs both peaked near 88 MiB. The eight-worker reference expands the affine preparation and evolves the complete suffix densely. Times cover preparation or planning through the last lookup and exclude top-level process startup, result-file writing and independent verification. RSS is the median process high-water mark for each route. [Block and dense trials](terminal-remap-trials.csv) · [Paired native trials](terminal-native-trials.csv)

## Correctness and replay

Qulacs evolved each complete authored circuit. Across 768 requested addresses, the maximum absolute complex-amplitude errors were 4.45e-18 for remapped blocks, 2.52e-10 for native remapped grouped and 7.89e-10 for eight-worker dense. The comparison uses physical amplitudes directly. The two native paths agreed within 4.78e-17. The fixtures time a CNOT suffix. Separate tests cover mixed X/SWAP/CNOT suffixes, a Hadamard boundary, wide addresses and dense fallback. [Selector tests](test_terminal_remap.py)

After amplitude lookup, sampling each full authored circuit at seeds 42, 159 and 1027 produced the same 256 shots in order as the pre-integration run. All 2,304 addresses matched byte for byte. [Reference digests](terminal-shot-reference.csv) · [Shot checks](terminal-remap-shots.csv)

Run both comparisons from the repository root with the benchmark's Qulacs Python environment active.

```sh
python docs/benchmarks/mixed-boundary/terminal_trials.py
python docs/benchmarks/mixed-boundary/terminal_trials.py --rust-comparison
```
