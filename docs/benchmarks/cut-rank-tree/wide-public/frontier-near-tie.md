# Choosing a smaller frontier table when work is close

December 4, 2026. On the logical 160-qubit seed-311 grid, allowing up to 3.125% more estimated work reduced the live boundary from 14 wires to 13. Peak RSS over 15 fresh processes fell from **15.28 to 10.28 MiB** with median public lookup time of **19.09 and 18.93 ms**. The dense complement showed the same reduction in boundary size. The shuffled layout retained its 14-wire plan.

The selector tries up to four low-degree starts. Among plans within 1/32 of the minimum estimated traversal work, it first minimizes the peak rolling-table size, then estimated work. An 8 MiB scratch allowance and the existing work limit bound admission. [Selector](../../../../crates/quantsim_core/src/core/compact/cut_tree/frontier.rs)

## Matched public lookup

The 228-qubit square has a 14 × 14 core and 32 exterior wires. The two 160-qubit fixtures have a 6 × 10 core, 16 additional CZ edges from the indicated seed, and 100 exterior wires. Each cell shows **median public lookup ms / maximum process RSS MiB** over five fresh single-worker processes on Apple M1 Max. The timer covers public method selection and six amplitude lookups on an already loaded circuit. RSS includes loading. The worker enforces the same 256 MiB process guard in every arm. [360 timing rows](frontier-near-tie.csv) · [Previous comparison](frontier-allowance.md)

| Core or edge seed | Graph | Order | Greedy 4 MiB | Greedy 8 MiB | Four starts 4 MiB | Four starts 8 MiB | Near tie 4 MiB | Near tie 8 MiB |
|---|---|---|---:|---:|---:|---:|---:|---:|
| 14 × 14 | grid | logical | heap guard | 224.90 / 27.42 | heap guard | 199.26 / 26.86 | heap guard | 206.17 / 26.92 |
| 14 × 14 | grid | shuffled | heap guard | 242.21 / 21.66 | heap guard | 178.21 / 22.88 | heap guard | 202.41 / 25.61 |
| 14 × 14 | complement | logical | RSS guard | 261.57 / 29.52 | RSS guard | 219.74 / 32.02 | RSS guard | 218.54 / 27.80 |
| 14 × 14 | complement | shuffled | RSS guard | 167.39 / 27.48 | RSS guard | 147.75 / 27.75 | RSS guard | 147.95 / 27.78 |
| 137 | grid | logical | 13.80 / 16.66 | 13.80 / 16.62 | 9.32 / 9.48 | 9.30 / 9.50 | 9.25 / 9.52 | 9.47 / 9.55 |
| 137 | grid | shuffled | 10.28 / 10.45 | 10.08 / 10.42 | 10.37 / 10.59 | 10.35 / 10.59 | 10.28 / 10.61 | 10.15 / 10.64 |
| 137 | complement | logical | 13.52 / 16.83 | 13.97 / 16.81 | 9.64 / 9.64 | 9.62 / 9.67 | 9.60 / 9.69 | 9.53 / 9.64 |
| 137 | complement | shuffled | 12.08 / 10.62 | 11.63 / 10.62 | 11.49 / 10.81 | 12.17 / 10.77 | 10.89 / 10.83 | 10.89 / 10.83 |
| 311 | grid | logical | 19.48 / 10.05 | 19.10 / 10.02 | 20.16 / 15.27 | 20.17 / 17.61 | 19.56 / 10.28 | 19.61 / 10.28 |
| 311 | grid | shuffled | heap guard | 35.24 / 22.25 | 19.92 / 19.23 | 19.56 / 19.25 | 19.79 / 19.28 | 19.92 / 19.28 |
| 311 | complement | logical | 19.41 / 10.19 | 19.51 / 10.19 | 19.66 / 15.42 | 19.92 / 15.44 | 19.62 / 10.42 | 19.81 / 10.44 |
| 311 | complement | shuffled | RSS guard | 35.74 / 22.41 | 20.14 / 19.42 | 20.05 / 19.44 | 19.72 / 19.44 | 19.98 / 19.47 |

At 4 MiB, the single start completed 6 of 12 fixtures and both four-start rules completed 8. All three 8 MiB arms completed all 12. The four earlier arms reproduced the previous guard outcomes, routes and successful amplitude digests.

## Paired memory and timing checks

Fifteen additional pairs of processes per fixture alternated the two four-start builds at 8 MiB. RSS columns show **minimum / median / maximum** of the process peaks. The logical cases used smaller tables and their RSS ranges overlapped. Across shuffled runs, both rules reached almost the same maximum RSS while individual processes varied by about 8 MiB. [Paired measurements](frontier-near-tie-pairs.csv)

| Seed-311 graph | Order | Minimum-work ms | Minimum-work RSS MiB | Near-tie ms | Near-tie RSS MiB |
|---|---|---:|---:|---:|---:|
| grid | logical | 19.09 | 9.62 / 9.75 / 15.28 | 18.93 | 7.11 / 7.19 / 10.28 |
| grid | shuffled | 19.35 | 11.17 / 11.19 / 19.25 | 19.57 | 11.20 / 18.33 / 19.28 |
| complement | logical | 20.16 | 9.80 / 15.39 / 15.44 | 19.54 | 7.31 / 8.44 / 10.45 |
| complement | shuffled | 19.75 | 11.36 / 13.39 / 19.45 | 19.74 | 11.39 / 14.47 / 19.47 |

Across 15 fresh pairs, median square lookup times differed by at most 0.5 ms between the two four-start rules. The shuffled grid took 138.6 ms under both rules.

## Selected traversals and amplitude checks

Each cell shows maximum live boundary wires / total boundary assignments over all layers. Graphs and their complements matched. Each admitted 4 MiB plan had the same dimensions as its corresponding 8 MiB plan. On logical seed 311 the narrower plan evaluated 2.26% more assignments. An untimed diagnostic recorded every selected plan separately from the measured workers. [72 traversal records](frontier-near-tie-plans.csv)

| Core or edge seed | Order | Greedy 8 MiB | Four starts 8 MiB | Near tie 8 MiB |
|---|---|---:|---:|---:|
| 14 × 14 | logical | 14 / 1,556,471 | 14 / 1,388,975 | 14 / 1,388,975 |
| 14 × 14 | shuffled | 14 / 1,080,615 | 14 / 955,719 | 14 / 955,719 |
| 137 | logical | 14 / 161,087 | 13 / 107,999 | 13 / 107,999 |
| 137 | shuffled | 13 / 121,807 | 13 / 121,807 | 13 / 121,807 |
| 311 | logical | 13 / 243,587 | 14 / 238,203 | 13 / 243,587 |
| 311 | shuffled | 15 / 425,387 | 14 / 235,451 | 14 / 235,451 |

All successful workers returned the same six complex values byte for byte for each graph across arm, trial and wire order. The query batch includes a duplicate address. Independent integer column transfer on the square and signed-path summation on the perturbed grids agreed within **2.05 × 10⁻¹⁶** relative error. This benchmark exercises public amplitudes. [Square reference](grid_widths.py) · [Perturbed reference](grid_perturbations.py) · [Worker](lookup.rs)

## Replay

Run from this directory on macOS with NumPy installed. Supply core sources for the original greedy rule, the strict minimum-work rule, and the current near-tie rule. The first two correspond to the frontier policies in `b767351` and `87ad01f`. Each builder compiles 4 and 8 MiB variants of the same guarded public worker. Use separate build directories for timing and trace executables. The six-arm sweep reused all four timing binaries from the previous comparison. SHA-256 for the additional near-tie timing binaries was `3455d693978e188bdc192177593de9dd14c5626b732ba2339623cac0bbbe5436` (4 MiB) and `3e0d713744f41f240e93c88d0d3a40513052e57f450cb112f23da0a712d13347` (8 MiB).

```sh
python3 frontier_allowance.py build "$GREEDY_CORE" "$ORDER_CORE" /tmp/frontier-timing --near-core "$NEAR_CORE"
python3 frontier_allowance.py run /tmp/frontier-timing /tmp/frontier-near-tie.csv --arms greedy4 greedy8 order4 order8 near4 near8
python3 frontier_allowance.py run /tmp/frontier-timing /tmp/frontier-near-tie-pairs.csv --arms order8 near8 --seeds 0 311 --repeats 15
python3 frontier_allowance.py build "$GREEDY_CORE" "$ORDER_CORE" /tmp/frontier-trace --near-core "$NEAR_CORE" --trace
python3 frontier_allowance.py trace /tmp/frontier-trace /tmp/frontier-near-tie-plans.csv --arms greedy4 greedy8 order4 order8 near4 near8
```
