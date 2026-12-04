# How long-range edges change the grid frontier

December 4, 2026. On a 6 × 10 grid joined to 100 exterior qubits, the public amplitude lookup completed every tested case with up to eight extra long-range edges under 256 MiB. With sixteen extra edges, two of eight cases stopped at the guard. Both failures occurred on the same shuffled topology. With twenty-four extra edges, all eight cases stopped.

| Extra long-range edges in sparse core | Cases completed | Greedy core width across all cases | Median lookup time across successful cases, ms (range) | Highest successful worker RSS, MiB |
|---:|---:|---:|---:|---:|
| 0 | 4/4 | 6 | 0.88–0.98 | 4.09 |
| 1 | 8/8 | 7 | 0.93–1.07 | 4.16 |
| 2 | 8/8 | 7–9 | 1.06–1.54 | 4.34 |
| 4 | 8/8 | 8–10 | 1.29–2.34 | 4.72 |
| 8 | 8/8 | 9–12 | 1.66–9.34 | 7.27 |
| 16 | 6/8 | 13–15 | 10.09–20.20 | 16.81 |
| 24 | 0/8 | 16–18 | — | — |

Each extra CZ joins two vertices at Manhattan distance six or greater. Two fixed shuffles of the eligible edges (seeds 137 and 311) supply nested perturbations. The dense counterpart is the exact graph complement on the 60 core vertices, so each added sparse edge removes one dense edge. Exterior connections, local phases, and indexed outputs stay fixed. Each case runs in the original logical order and with the same physical wire permutation as the earlier grid sweep. A single zero-edge fixture suffices for both edge seeds. [Fixture and independent verification](grid_perturbations.py)

The difference between physical orders follows from tie-breaking in the planner. For the sixteen-edge core from seed 311, replaying the greedy order gives 13 live boundary bits in the logical layout and 15 in the shuffled layout. At 256 bytes per assignment those rolling tables need 2 and 8 MiB respectively. The second exceeds the planner's 4 MiB scratch allowance. Sparse and complemented versions follow the same boundary shape. The width reported here is the peak along the current greedy order. Other orderings can have different widths. [Frontier selection](../../../../crates/quantsim_core/src/core/compact/cut_tree/frontier.rs)

Each timing is the median of three fresh single-worker native processes on Apple M1 Max, from public dispatch through the return of six amplitudes. Peak RSS includes loading the circuit. The process has the existing 256 MiB memory guard and five-second deadline. All 126 successful trials selected the tree and agreed with an independent integer phase sum in logical order. Maximum relative error was 2.10 × 10⁻¹⁶. The two zero-edge output digests reproduced the earlier benchmark. Both layouts returned identical bytes wherever both completed. The remaining 30 trials stopped at an allocation guard and returned no result. The exact oracle runs only for successful calls, with its own ceiling of 65,536 simultaneous sign keys and one million cumulative incoming keys per distinct address. [156 process measurements](grid-perturbations.csv) · [Prior grid sweep](adaptive-frontier.md)

From this directory, use the guarded release worker built by the wide benchmark. The measured worker SHA-256 is `e61aecb33ad7d9092e485845b58c01c2577b0a592165a9eb57aede2fbf75c565`.

```sh
python3 grid_perturbations.py /tmp/quantsim-expanded-frontier/worker /tmp/grid-perturbations.csv
```
