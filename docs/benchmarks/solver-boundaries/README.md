# Crossing compact solver boundaries

These native CPU runs compare the automatic compact solver at `c61d834` with the terminal diagonal and known-basis planning changes. The circuits are deliberately equivalent across some layouts. A chain of neighboring CNOTs and a fanout of CNOTs produce the same GHZ state. Appending T to the last wire changes its relative phase and preserves its computational-basis probabilities.

## Results

At 24 wires, the fanout GHZ circuit with a final T moved from grouped evolution to a Clifford tableau with a diagonal suffix. The native editor Run took **868.11 → 0.067 ms** and peak RSS fell from **520.64 → 8.16 MiB**. Appending H after T took **879.91 → 882.53 ms** and used approximately **521 MiB** on both revisions. The neighboring-chain preparation with the same final T kept its paired-site MPS. A [subsequent benchmark](../terminal-basis/README.md) measures the same H case after adding one-wire basis readout.

| Core workload | Wires | Automatic plan and result before → after | Core ms before / after | Peak RSS MiB before / after |
|---|---:|---|---:|---:|
| Fanout, T | 18 | Grouped → Clifford + diagonal | 4.333 / 0.035 | 10.66 / 2.30 |
| Fanout, T | 22 | Grouped → Clifford + diagonal | 54.856 / 0.032 | 130.73 / 2.31 |
| Fanout, T | 24 | Grouped → Clifford + diagonal | 205.097 / 0.032 | 514.75 / 2.33 |
| Fanout, Clifford only | 24 | Tableau both | 0.032 / 0.034 | 2.33 / 2.33 |
| Neighboring chain, T | 24 | MPS both | 0.070 / 0.065 | 2.34 / 2.39 |
| Fanout, T then H | 24 | Grouped both | 227.166 / 226.429 | 514.83 / 514.84 |
| Fanout, T, reverse CNOTs, H | 18 | Grouped both | 7.218 / 7.073 | 10.72 / 10.75 |
| Crossing Bell pairs | 32 | MPS trial then grouped → directly grouped | 32.119 / 0.092 | 6.94 / 2.42 |
| Same crossing pairs with concealed input | 32 | MPS trial then grouped, both | 31.769 / 31.603 | 7.02 / 7.03 |
| Six successive selected prefixes | 22 | Two grouped prefixes move to Clifford + diagonal | 182.303 / 102.399 | 130.91 / 130.89 |

For the concealed-input control, requesting grouped explicitly took 0.081 ms on the updated build. This leaves a measured cost for conservative trial and replay. For a second workload, all 65,536 scalar amplitude lookups on three 16-wire shuffled circuits took **6.18–6.35 ms before and 6.70–6.96 ms after**. Peak RSS fell from 7.61–7.64 MiB to 6.42 MiB. The editor's usual readout at 22 wires on the same three seeds went from 462–463 ms to 0.255–0.260 ms. [300 core trials](time.csv) · [78 editor trials](editor.csv)

### Editor memory

The following are medians of three fresh editor processes. The estimate is taken before the first Run or prefix selection. All memory columns use MiB. The heap increase counts the peak additional bytes requested by Rust allocations. RSS includes the application runtime.

| Editor workload | Wires | Run or selections ms before / after | Buffer estimate before / after | Heap increase before / after | Peak RSS before / after |
|---|---:|---:|---:|---:|---:|
| Fanout, T | 24 | 868.110 / 0.067 | 512.220 / 0.231 | 384.014 / 0.016 | 520.64 / 8.16 |
| Neighboring chain, T | 24 | 0.681 / 0.765 | 512.220 / 0.235 | 0.059 / 0.059 | 8.20 / 8.38 |
| Fanout, T then H | 24 | 879.909 / 882.525 | 512.220 / 512.220 | 384.014 / 384.014 | 520.72 / 520.72 |
| Crossing Bell pairs | 32 | 31.454 / 0.461 | 0.227 / 0.227 | 3.644 / 0.027 | 12.69 / 8.27 |
| Concealed input | 32 | 31.367 / 31.344 | 131072.231 / 2048.231 | 3.644 / 3.644 | 12.67 / 12.72 |
| Six selections | 22 | 797.419 / 403.005 | 128.220 / 128.220 | 160.025 / 96.015 | 202.73 / 138.78 |

The previous estimate underestimated the live allocations on the crossing-pairs Run. The updated planner takes grouped directly. When the known-basis proof is obscured, the estimate includes the possible native grouped-retry budget and substantially exceeds the measured allocation. The six-selection workload can hold an earlier readout while building its replacement, so the initial full-run estimate has a different scope from the maximum across all six actions.

## Verification

Each random fixture permutes the physical wire order, prepares an entangled Clifford state, and appends T, controlled phase, and Rz with seed-dependent angles. A second family adds a final H. The probe compares every complex amplitude with independent f32 dense evolution for three seeds at both 8 and 16 wires. The wide GHZ cases check both branches, the addresses produced by a later H, and an unsupported address against analytic amplitudes. The 18-wire echo undoes the fanout and applies H to the root. This converts the T phase into the two probabilities (1 ± 1/√2)/2.

The 32-wire fixture starts with controlled rotations on known zero wires, creates eight Bell pairs and moves their ends apart with SWAP. Every supported amplitude must be 1/16. The probe checks all 256 supported addresses and 256 neighboring zero addresses. Two extra layers of H preserve the input but obscure the classical-bit proof, forcing a genuine MPS trial and grouped replay. Direct grouped execution supplies a matched control.

Across the three shuffled 16-wire terminal-diagonal circuits, the maximum absolute error for the full vector was **7.96 × 10⁻⁹**. Across all shuffled widths, tails and seeds, the maximum was **4.89 × 10⁻⁸**. The final H in the 18-wire interference echo matched analytic complex amplitudes within **1.25 × 10⁻¹⁶**.

All **768/768** shots on the six switched single-prefix circuits matched the Clifford prefix stream in order. The earlier grouped stream agreed in **58/128** positions on each of the three fanout widths and **0/128** on each of the three 16-wire shuffled inputs. The six-prefix stepped sequence agreed with its prior revision in **628/768** positions, with every difference occurring on a switched prefix. Across all 28 cases **3,490/4,224** ordered outcomes matched between revisions. Every compared step that kept the same backend preserved its whole trace.

Each verification run repeats the same 128 shots on the same state, checks support against its reference and compares the full ordered shots between revisions. The prefix column separately counts matches to the original Clifford tableau's seeded stream. The six-step sequence selects the Clifford prefix, T, H, T, Clifford prefix, and H, rebuilding from the authored circuit at each selection. [Verification by circuit, width and seed](verify.csv)

## Measurement

Core times start from the authored circuit, then include planning, execution and the specified amplitude lookups. They exclude circuit construction, reference evolution, shot verification and destruction of the completed state. Random-circuit timings include a full export by individual lookups, which has a different cost from five GHZ queries. Process RSS includes all of these allocations whenever present.

The editor measurement calls the native Run action or six timestep selections, with its normal amplitude and sampling readouts, excluding painting. It records the editor's full-run simulation-buffer estimate before execution, allocator-requested live heap before the action, peak requested heap during the action, and whole-process peak RSS. The increment over pre-run heap omits already-live buffers included in the estimate. The UI memory estimate, allocator measurements and RSS have different scopes.

On December 3, 2026 the final builds included the grouped Rz kernel, the revised phase eligibility check and cached editor buffer estimates. All editor rows and ordered-seed checks were rerun. Of 300 timed core records, 140 were refreshed for the fanout T, fanout H, fanout echo, repeated prefixes, and both shuffled 16-wire workloads. The other 160 are from the earlier matched run on the same machine and cover unmodified execution paths, including explicit grouped controls. The probe asks the public API for the fresh estimate before each process’s first action. Paint and repeated per-frame estimate retrieval are outside the timers. Both revisions used one Rayon worker, native optimized release libraries and rustc 1.99.1 on arm64 macOS. All 300 timed core workers, 56 verification workers and 78 editor workers finished within the limits. Each trial starts a fresh process. The runner alternates which revision goes first. The largest unrestricted dense factor in this suite is 24 wires. Its 32-wire fixtures contain only independent Bell pairs. The runner enforces a 60-second process deadline and rejects completed runs above 1 GiB peak RSS. On Linux it also sets a 1 GiB data-segment limit. [Core trials](time.csv) · [Editor trials and memory](editor.csv)

## Replay

From the repository root, use a scratch directory outside the source tree. The build script extracts the baseline from Git and exposes its existing buffer estimator to the measurement worker. The updated build reads the working checkout. Each benchmark worker links the locked release build of the corresponding core or UI. The editor uses the same allocator meter as the existing audit benchmark.

```sh
B=docs/benchmarks/solver-boundaries
OUT=/tmp/quantsim-solver-boundaries
for REV in baseline updated; do
    python3 "$B/build.py" "$REV" core "$OUT"
    python3 "$B/build.py" "$REV" editor "$OUT"
done
python3 "$B/run.py" "$OUT" "$OUT/results" verify
python3 "$B/run.py" "$OUT" "$OUT/results" time --trials 5
python3 "$B/run.py" "$OUT" "$OUT/results" editor --trials 3
```

[Current pressure tests and speculative rank checks](pressure.md) · [Wide MaxCut application](../maxcut/README.md)
