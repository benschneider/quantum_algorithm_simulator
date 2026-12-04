# Rectangular graph-phase frontier sweep

December 4, 2026. The benchmark widens and lengthens the grid core under the existing 256 MiB per-worker guard. Each shape is tested as a grid and as its dense core complement, in logical and shuffled wire order. All exterior wires join the entire core. The same seeded odd phase exponents, terminal Hadamards and six requested addresses are used on both builds. The 6 × 10 and 10 × 10 fixtures reproduce the earlier sweep. [Previous sweep](adaptive-frontier.md)

The inline integer accumulator increased completions from **56/68 to 64/68** graph and order combinations. The 12 × 12 and 13 × 13 cores and their complements now fit in both orders. All 14 × 14 workers reached a guard. The largest relative error against the exact reference across successful cases was 2.91 × 10⁻¹⁶. Successful outputs matched byte for byte across wire orders, repeats and builds whenever both builds completed.

Each timing range below spans the four medians for the grid, its complement and the two wire orders. Peak RSS is the maximum of the twelve trials on the updated build.

| Grid core | Total qubits | Before, ms | After, ms | After peak RSS, MiB |
|---|---:|---:|---:|---:|
| 6 × 10 | 160 | 0.88–1.49 | 0.87–1.30 | 4.14 |
| 6 × 21 | 160 | 1.02–1.31 | 1.02–1.38 | 4.59 |
| 6 × 22 | 160 | 12.28–12.82 | 1.41–1.79 | 4.61 |
| 6 × 40 | 272 | 24.41–25.73 | 2.56–3.87 | 7.83 |
| 6 × 42 | 300 | 25.54–27.99 | 2.94–4.33 | 8.84 |
| 6 × 43 | 300 | 25.62–27.88 | 5.56–7.36 | 8.94 |
| 6 × 80 | 512 | 50.26–58.22 | 10.22–22.39 | 21.36 |
| 6 × 85 | 560 | 53.89–61.19 | 11.44–19.35 | 24.64 |
| 6 × 86 | 560 | 53.93–62.16 | 53.80–61.06 | 24.70 |
| 10 × 10 | 160 | 4.17–4.63 | 4.08–4.53 | 5.08 |
| 10 × 12 | 160 | 5.87–6.34 | 5.79–6.43 | 5.14 |
| 10 × 13 | 160 | 118.99–128.86 | 10.86–12.50 | 6.09 |
| 11 × 11 | 160 | 9.09–9.88 | 9.09–9.95 | 6.19 |
| 11 × 12 | 160 | 205.87–228.93 | 18.44–21.71 | 7.58 |
| 12 × 12 | 160 | Guard | 39.00–43.06 | 11.11 |
| 13 × 13 | 201 | Guard | 92.68–102.94 | 19.14 |
| 14 × 14 | 228 | Guard | Guard | — |

At 126 versus 132 core vertices, the 6 × 21 and 6 × 22 strips now have similar indexed lookup costs. Crossing from the 510-vertex to the 516-vertex strip raises time again when the coefficient bound requires heap-backed arbitrary precision. Both of these fixtures keep total width at 560. The wider 13 × 13 square needs an estimated 4 MiB for two rolling tables at a 13-wire boundary. A 14-wire boundary with the same coefficient width would need 8 MiB, above the current 4 MiB frontier allowance.

The earlier 66-fixture sweep also reproduced all 64 successful amplitude digests, all route choices and both guard stops on the updated build. Adding long-range edges to the 6 × 10 core exposed sensitivity to wire order. Full-register seeded measurements extended through 192 qubits. [Earlier manifest](adaptive-frontier.md) · [Long-range edge sweep](grid-perturbations.md) · [Full-register shots](wider-grid-marginals.md) · [Ordinary sampler controls](grid-public-shots.md)

## Measurement

Each timing covers solver selection and the six public amplitude queries after circuit loading. The CSV records three fresh single-worker release processes per shape, graph, order and build on an Apple M1 Max, with build order alternated per trial. Peak RSS includes loading. A guard entry means the worker stopped before allocating past its limit. Its observed RSS at that point does not predict how much memory an unguarded run would have consumed. [Raw trials](grid-widths.csv)

## Independent check

For each column of the logical grid, the reference sums over all column assignments. Within-column edges supply diagonal signs. The Hadamard butterfly across consecutive column assignments supplies the horizontal edge signs. The exterior contributes a factor depending on the parity of the number of selected core wires. Complementing the grid adds the sign of a complete graph on those selected wires, so four residue classes modulo four suffice for both graphs. A four-point Fourier sum separates these residues. The implementation uses arbitrary-precision integer coefficients for eighth roots of unity and converts to complex amplitudes only at the end. Scratch for a reference column is capped at 16,384 assignments. The original pending-parity oracle independently cross-checks the 6 × 10 control. [Verification and replay driver](grid_widths.py)

Replay the two guarded release workers from this directory with Python and NumPy.

```sh
python3 grid_widths.py /tmp/before/worker /tmp/after/worker /tmp/grid-widths.csv
```

The worker SHA-256 digests were `1fda7868120e272c83859e2464d249edc9356844267f3a34cc2f5eacd7a3bbcb` before and `e61aecb33ad7d9092e485845b58c01c2577b0a592165a9eb57aede2fbf75c565` after.
