# Choosing the wire order of a quantum decision diagram

December 2, 2026 · Apple M1 Max · native release · one worker. This experiment uses Quantsim's existing binary64 weighted decision diagram. Each node branches on one wire, with the highest internal wire visited first. Only the internal wire order changes. All methods preserve authored gate order, logical operands, amplitude addresses, and output labels.

## Selection

The baseline uses descending physical wire labels from root to leaf. A second order puts the highest-degree wires first, retaining authored order on ties. A third walks the interaction graph depth first, starting at a lowest-degree wire. For each order, the structural selector counts how many wires already visited still touch a wire on the other side of each cut. It minimizes the largest count, then the sum of counts, breaking ties in favor of authored order, degree order, then the walk. For these fixtures every interacting pair occurs once. The structural selector evolves a single diagram.

A separate prefix selector builds the first 12 interactions under both authored and degree orders and continues with the smaller reachable node count (authored wins ties). Identical orders share one build. Timing covers generating the candidate order or orders, preparing the state, the prefix checkpoint, all gates including the optional final H, and the final reachable-node count. Checking a proposed order against the entire circuit assumes the prefix being simulated is already known.

## Results at 100 wires

Medians use completed runs. Memory is whole-process peak RSS in decimal MB from separate timing workers. “Stopped” means the experimental limit was reached. For the QDD this was 16,384 reachable nodes checked after each two-wire update when the allocated node count crossed the threshold, and after the final H. For the production solver this was the 250 MB allocation guard. These two limits measure different things.

| Signed-phase circuit | Authored QDD fits | Degree QDD fits | Prefix selector fits | Structural selector fits | Selected order | Median nodes | Median ms | Median MB |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| Star, hub at root | 5/5 | 5/5 | 5/5 | 5/5 | Authored | 199 | 2.97 | 3.65 |
| Star, hub at bottom | 0/5 | 5/5 | 5/5 | 5/5 | Degree | 199 | 2.93 | 3.64 |
| Star, shuffled wires | 1/5 | 5/5 | 4/5 | 5/5 | Degree | 199 | 2.94 | 3.64 |
| Two hubs, shuffled wires | 0/5 | 5/5 | 4/5 | 5/5 | Walk | 297 | 3.57 | 3.67 |
| Chain, authored order | 5/5 | 5/5 | 5/5 | 5/5 | Authored | 199 | 2.94 | 3.64 |
| Same chain, shuffled wires | 0/5 | 0/5 | 0/5 | 5/5 | Walk | 199 | 3.08 | 3.65 |
| Random tree | 0/5 | 0/5 | 0/5 | 5/5 | Walk | 2,663 | 24.06 | 5.06 |
| Random tree plus 50 extra edges | 0/5 | 0/5 | 0/5 | 0/5 | Stopped | — | — | — |

On the naturally ordered chain the production MPS took 0.11 ms at 2.56 MB. It remains the preferred route there. Other 100-wire production cases encountered the process allocation guard. Adding H to the hub of the bottom-hub star or the two-hub circuit preserved all five structural-selector completions (395 and 489 median nodes, respectively). The random graph with a final H also stopped in every wide run.

## Fixtures, correctness and sampling

Five saved preparation and sign masks use the first five rows of the [100-wire replay masks](../cz-tableau-graphs.csv). Seeds 53, 103, 197, 311 and 509 choose the shuffled wire labels and random graphs. The same sign choices and gate order are used under each relabeling of a family. The circuit prepares a uniform superposition with local signs and applies controlled phases of +i or −i on the graph edges. Tree layouts have n−1 interactions. The random graph adds n/2 distinct edges to a random recursive tree. The two-hub graph connects two adjacent centers with alternating leaves. The optional final H acts on the logical first wire, after physical relabeling.

Separate verification workers compared all 4,096 amplitudes for 12-wire inputs and 358 address probes for each completed 100-wire input with the analytic quadratic phase. The final-H oracle sums or subtracts two amplitudes. For the structural selector this gave 241,390 comparisons with maximum error below 1.16 × 10⁻¹⁴ in units of 2⁻ⁿᐟ².

For every completed QDD case the runner compared each generated joint shot with an independent sampler that computes the exact conditional branch probabilities for that wire order, using three RNG seeds and 256 shots per seed. With final H the conditional probability also accounts for interference from the still-unassigned neighbor bits. All 76,800 structural-selector shots agreed with this oracle. At 12 wires just 14 of 42,240 ordered shots matched the production compact solver at the same seed. Reordering changes the association between RNG draws and physical wires; existing production samplers also have their own draw conventions. The prototype is a benchmark backend. It does not provide production seed-stream compatibility.

## Partition refinement at 100 wires

December 2, 2026. We compared the original structural selector, a standalone refined order, a selector that always considers refinement, and a selector that considers it only on forests when the original maximum frontier exceeds one. Refinement repeatedly splits each remaining group by adjacency to the selected wire, places the touched groups first and chooses the wire with the fewest remaining neighbors from the first group. Wire label breaks ties. This is our adaptation of a partition-refinement idea from [Ng's Sparse Days abstract](https://sparsedays.cerfacs.fr/wp-content/uploads/sites/72/2025/05/Sparse-days-2025-booklet.pdf#page=3).

The first five seeds informed the forest rule. Five further seeds (601, 701, 809, 907 and 1009) used replay masks 5–9. The table gives medians across all ten, with a fresh process per observation and release timing from order selection through the final node count. Peak reachable nodes were measured in separate replays after preparation and after each interaction, including the final H when reached. RSS uses decimal MB.

| 100-wire case | Completed per selector | Current / forest rule, ms | Current / forest rule, peak RSS MB | Current / forest rule, peak nodes |
|---|---:|---:|---:|---:|
| Star, hub at root | 10/10 | 2.86 / 2.87 | 3.67 / 3.67 | 199 / 199 |
| Star, hub at bottom | 10/10 | 2.92 / 2.88 | 3.65 / 3.65 | 199 / 199 |
| Star, shuffled | 10/10 | 2.88 / 2.88 | 3.65 / 3.65 | 199 / 199 |
| Two hubs, shuffled | 10/10 | 3.55 / 3.68 | 3.67 / 3.76 | 297 / 199 |
| Chain, authored | 10/10 | 2.90 / 2.85 | 3.65 / 3.64 | 199 / 199 |
| Chain, shuffled | 10/10 | 2.97 / 3.01 | 3.67 / 3.67 | 199 / 199 |
| Random tree | 10/10 | 40.03 / 8.50 | 6.89 / 4.06 | 3,874 / 663 |
| Random tree + 50 edges | 0/10 | 29.19 / 29.10 to stop | 14.36 / 14.35 | 17,500 / 17,500 |
| Bottom-hub star, final H | 10/10 | 3.15 / 3.12 | 3.67 / 3.66 | 395 / 395 |
| Two hubs, final H | 10/10 | 4.10 / 3.78 | 3.85 / 3.75 | 540 / 297 |
| Random tree + 50 edges, final H | 0/10 | 29.09 / 29.54 to stop | 14.35 / 14.35 | 17,500 / 17,500 |

Across the same 90 completed wide cases, summed runtime was 710.51 ms for the original selector, 362.74 ms for standalone refinement, 339.38 ms when always considering refinement and 335.52 ms for the forest rule. Maximum observed RSS among completions was 13.34, 4.08, 4.10 and 4.10 MB respectively. These totals weight each saved case once. On just the five held-out random trees, the forest rule reduced median time from 44.22 to 8.91 ms and median peak RSS from 6.91 to 4.10 MB.

The cyclic graphs reached the node guard during the tree prefix, before any of the 50 extra interactions. Lookahead at those edges changes the ordering of the same prefix. The unrestricted selector chose refinement on all ten. It applied a median of 56.5 of 149 interactions before stopping, versus 43 with the forest rule, and used 17.52 versus 14.35 MB. Time to stop measures different amounts of work. Neither setting completed a cyclic graph at this guard.

Each of the four methods passed 482,780 amplitude comparisons across 12 and 100 wires (maximum scaled error 1.16 × 10⁻¹⁴ or less) and all 153,600 per-order seeded shots. The forest rule matched the existing production sampler on only 31 of 84,480 same-seed 12-wire shots. Production routing and sampling were left unchanged.

[Matched raw trials for all four selectors](refinement-trials.csv)

## Replay

On macOS, run from the repository root:

```sh
cargo build --locked --release --manifest-path docs/benchmarks/qdd-order/Cargo.toml --target-dir target
python3 docs/benchmarks/qdd-order/run.py
python3 docs/benchmarks/qdd-order/run.py --refinement
```

[Per-layout summary](summary.csv) · [Raw fresh-process trials](trials.csv) · [Ordering and correctness checks](src/main.rs)
