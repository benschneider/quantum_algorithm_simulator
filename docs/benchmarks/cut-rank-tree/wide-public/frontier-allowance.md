# Frontier traversal and scratch allowance

December 4, 2026. Four builds ran six public amplitude queries on twelve matched fixtures under the existing 256 MiB process guard. At a 4 MiB frontier allowance, trying up to four low-degree starting wires increased completions from **6/12 to 8/12**. Raising the allowance to 8 MiB admitted all twelve fixtures with either ordering. The combined method reduced time on the square and on the difficult shuffled perturbation. All successful outputs matched byte for byte between builds and wire orders. [Raw process results](frontier-allowance.csv)

The 14 × 14 core has 32 fully joined exterior wires (228 total). The 6 × 10 core has 100 exterior wires (160 total) and 16 additional long-range CZ edges drawn with the same two seeds as the earlier perturbation sweep. Each dense complement inverts the edges of the core and retains the original exterior.

| Core and edge seed | Graph | Wire order | Greedy 4 MiB | Greedy 8 MiB | Up to four starts, 4 MiB | Up to four starts, 8 MiB |
|---|---|---|---:|---:|---:|---:|
| 14 × 14 | grid | logical | heap guard | 253.37 / 28.67 | heap guard | 233.26 / 29.66 |
| 14 × 14 | grid | shuffled | heap guard | 170.40 / 28.89 | heap guard | 145.72 / 27.66 |
| 14 × 14 | complement | logical | RSS guard | 235.34 / 27.48 | RSS guard | 214.05 / 27.73 |
| 14 × 14 | complement | shuffled | RSS guard | 167.07 / 30.53 | RSS guard | 147.10 / 27.78 |
| 6 × 10, 137 | grid | logical | 13.67 / 16.66 | 13.88 / 16.66 | 8.98 / 6.75 | 9.01 / 7.78 |
| 6 × 10, 137 | grid | shuffled | 9.86 / 10.45 | 9.95 / 10.42 | 10.09 / 10.59 | 10.05 / 8.33 |
| 6 × 10, 137 | complement | logical | 13.53 / 16.83 | 13.51 / 16.83 | 9.41 / 9.62 | 9.29 / 7.94 |
| 6 × 10, 137 | complement | shuffled | 10.32 / 10.61 | 10.19 / 10.61 | 10.38 / 10.75 | 10.43 / 10.80 |
| 6 × 10, 311 | grid | logical | 19.05 / 10.03 | 18.65 / 10.00 | 19.03 / 15.23 | 19.27 / 15.28 |
| 6 × 10, 311 | grid | shuffled | heap guard | 34.36 / 22.22 | 18.69 / 19.22 | 19.48 / 19.25 |
| 6 × 10, 311 | complement | logical | 19.66 / 10.19 | 19.73 / 10.20 | 20.60 / 15.41 | 19.91 / 15.42 |
| 6 × 10, 311 | complement | shuffled | RSS guard | 36.06 / 22.44 | 20.26 / 19.42 | 19.73 / 19.42 |

Each numeric cell gives **median public lookup ms / maximum process RSS MiB** from five fresh, single-worker release processes on Apple M1 Max. Build order rotates so each arm runs in every timing position. The timer covers solver selection and six amplitudes after loading. RSS includes loading and fallback allocations. An entry marked as a guard produced no amplitudes. The allocator can reject a prospective allocation before the recorded RSS reaches 256 MiB. Raw rows include wall time and observed RSS for guard stops.

## What changed in the chosen traversal

The native diagnostic reports the maximum live boundary and the sum of boundary assignments over all layers in the selected contraction. The graph and its complement used identical plan sizes in all matching cells. The numbers below compare the two traversals at 8 MiB, where every fixture produced a plan. Each successful 4 MiB plan matched its corresponding 8 MiB plan. [Selected plans](frontier-allowance-plans.csv)

| Core and edge seed | Wire order | Live wires, greedy / up to four starts | Total assignments, greedy / up to four starts |
|---|---|---:|---:|
| 14 × 14 | Logical | 14 / 14 | 1,556,471 / 1,388,975 |
| 14 × 14 | Shuffled | 14 / 14 | 1,080,615 / 955,719 |
| 6 × 10, 137 | Logical | 14 / 13 | 161,087 / 107,999 |
| 6 × 10, 137 | Shuffled | 13 / 13 | 121,807 / 121,807 |
| 6 × 10, 311 | Logical | 13 / 14 | 243,587 / 238,203 |
| 6 × 10, 311 | Shuffled | 15 / 14 | 425,387 / 235,451 |

The 196-wire square requires 256-bit coefficients. Two rolling tables at a 14-wire boundary therefore cost 8 MiB. Every tested start needed that width. For the 60-wire perturbed regions the coefficients use 128 bits, so the same width costs 4 MiB. The alternative start brought shuffled seed 311 from 15 down to 14 live wires. On logical seed 311 it chose a wider boundary for a small reduction in total work. Peak RSS consequently increased by about 5 MiB there, without a repeatable runtime advantage.

The measured revision, `87ad01f`, introduced the 8 MiB allowance and up to four starts. The first plan is retained immediately when its average table size is at most one assignment per region wire. That revision chose the admissible traversal with the lowest estimated work. The follow-up measures how favoring smaller tables in a near tie changes that choice. [Near-tie comparison](frontier-near-tie.md) Replaying the earlier 66-fixture manifest preserved every route, all 64 successful amplitude digests and both guard stops. [Implementation](../../../../crates/quantsim_core/src/core/compact/cut_tree/frontier.rs) · [Original manifest](adaptive-frontier.md)

## Correctness and replay

The 14 × 14 reference performs exact integer Walsh transforms between logical columns, and a four-term Fourier sum for the exterior and complement phases. The perturbed fixture reference independently groups path contributions by pending CZ signs. Both convert the final integer coefficients to complex numbers at high precision. The largest relative discrepancy was **2.0412 × 10⁻¹⁶**. All 190 successful trials produced the same six complex amplitudes byte for byte for a fixture across arms and physical layouts, including a duplicate query. The 50 remaining trials produced a guard stop. [Square reference](grid_widths.py) · [Perturbed reference](grid_perturbations.py) · [Replay driver](frontier_allowance.py)

From this directory, pass the preceding single-start and new multiple-start core source directories. The builder copies both to temporary locations, selects one or four starts, changes the internal rolling-table allowance, and compiles the same guarded native executable for every variant. For a single-checkout replay of these four arms, pass the core directory at `87ad01f` as both source arguments. The historical baseline binary came from the preceding single-start source. The second pair of commands repeats one untimed diagnostic run per arm and fixture, emitting the chosen table sizes.

```sh
python3 frontier_allowance.py build /path/to/single-start/quantsim_core /path/to/multistart/quantsim_core /tmp/frontier-arms
python3 frontier_allowance.py run /tmp/frontier-arms /tmp/frontier-allowance.csv
python3 frontier_allowance.py build /path/to/single-start/quantsim_core /path/to/multistart/quantsim_core /tmp/frontier-traces --trace
python3 frontier_allowance.py trace /tmp/frontier-traces /tmp/frontier-allowance-plans.csv
```

Measured SHA-256 worker identities in column order were `e61aecb33ad7d9092e485845b58c01c2577b0a592165a9eb57aede2fbf75c565`, `99121f60c8e06311088017c2de46a21ef1ca85d92964eb4e61cf136530e38b98`, `1f20d5935e4b0bfb2f7c4c3d07436c40f73ca2fb2b554ff1faad09c67f4d7b26` and `d9819b07bb833f9a42921da916b07003edddef47625b3cce0d3f88319784d2eb`.
