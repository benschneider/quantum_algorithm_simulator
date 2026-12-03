# Two phase cycles with one shared control

At 100 wires, automatic readout of two cycles sharing one exterior control completed in 0.57–0.60 ms at 2.79 MB peak RSS. Moving one edge made the two cycles disjoint and the 5 GB heap guard fired during evolution. Both shapes had the same number of gates, terminal Hadamards, signed inputs and edges per cycle. [Native trials](shared-cycle-trials.csv)

| Wires | Wire order | One ring before / after (ms) | Shared-control before | Shared-control after (ms) | Shared after peak RSS (MB) | Shared after cold minimum (µs) | Disjoint before / after |
|---:|---|---:|---|---:|---:|---:|---|
| 12 | Natural | 0.308 / 0.327 | 0.303 ms | 0.319 | 3.16 | 30.3 | 0.320 / 0.322 ms |
| 12 | Shuffled | 0.303 / 0.314 | 0.306 ms | 0.308 | 3.16 | 29.8 | 0.319 / 0.317 ms |
| 54 | Natural | 0.293 / 0.292 | Heap guard | 0.296 | 2.70 | 17.8 | Guard / guard |
| 54 | Shuffled | 0.288 / 0.289 | Heap guard | 0.282 | 2.70 | 17.3 | Guard / guard |
| 100 | Natural | 0.517 / 0.536 | Heap guard | 0.601 | 2.79 | 52.6 | Guard / guard |
| 100 | Shuffled | 0.567 / 0.565 | Heap guard | 0.574 | 2.79 | 40.0 | Guard / guard |

Each successful time is a median over five fresh release processes using one worker and one fixed circuit per layout. Timing includes authoring, automatic evolution, a cold minimum-supported-address query, 64 amplitude lookups (all 4,096 at 12 wires), and 256 shots. Guarded cases ran once and reached about 4.298 GB process RSS before the next heap allocation was refused. At 100 wires the returned shared-control state held 7,264 bytes in both layouts. The 12-wire controls used ordinary grouped evolution.

## Selector and fixtures

The graph used for selection connects each terminal H target to its exterior phase controls. For a graph with two independent cycles, peel the degree-one branches. Only exterior vertices with at least three remaining neighbors can break both cycles. Removing a candidate and checking the remaining graph for cycles distinguishes a shared control from the ends of a bridge joining disjoint cycles. For a qualifying control, the existing forest support calculation tries its two values. Amplitudes and sampling use the full phase graph. The implementation limits this search to cycle rank two. [Core and admission tests](../../../crates/quantsim_core/src/core/grouped/independent.rs)

The fixtures start with the same alternating path. Each adds two positive controlled quarter turns. At 12, 54 and 100 wires each cycle has 6, 20 and 34 edges respectively. Moving one chord changes a figure-eight into two cycles joined by a bridge. The logical gate sequence and source mask are fixed across physical wire layouts; mask 0 supplies the variable signs, seed 4517 permutes the wires, and seed 42 drives sampling. [Fixture generator](src/bin/tree_readout.rs)

## Independent checks

* On the four newly admitted wide workloads, 256 of 256 complex amplitude probes and 1,024 of 1,024 ordered shots matched exactly. All ten workloads completing on both builds had byte-identical amplitude and shot evidence. An independent integer calculation minimized the physical address over all exterior assignments by variable elimination. It reproduced every reported minimum across the 24 distinct completed build/fixture combinations. [Verification data](shared-cycle-verification.csv)
* The public regression compares 54-wire figure-eight and theta graphs against an exhaustively evolved 12-wire core in both wire orders. All 65,536 amplitudes, four minima and 1,024 ordered shots matched exactly. A separate selector test checks all 512 simple 3-by-3 bipartite graphs under three wire relabelings against an independently enumerated cycle space. [Public regression](../../../crates/quantsim_core/tests/compact_phase_layer/single_cycle_readout.rs)

## Replay

Compile the current benchmark worker against both cores. To reconstruct the measured single-cycle core, apply the [production-source patch](single-cycle-baseline.patch) to a separate checkout of `0df745fb7124aad4f9c63c3321b9355c3535abf1`. Use the current benchmark directory in both builds. The release worker SHA-256 digests are `4cf573fded0a64346079f151b285d4e1079ebb7a432a0ebe4f846a5dc922820c` for the baseline and `db7acc8e78e659447a403c2aa73545aab3eecbe5cfdf20edc5d2853f4210eef4` for the candidate.

```sh
bench=docs/benchmarks/entropy-budget
for width in 12 54 100; do
  TREE_TRACE_STAGES=1 python3 "$bench/tree_sweep.py" --before "$BEFORE" --after "$AFTER" \
    --width "$width" --family ring shared disjoint --orders natural shuffled --masks 0 \
    --shots 256 --repeats 5 --measure-support --results target/shared-cycle-replay.csv \
    --evidence target/shared-cycle-replay-evidence
done
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --bin tree_verify --target-dir target
python3 "$bench/check-tree-evidence.py" target/shared-cycle-replay.csv --check-cycle-minima \
  --evidence target/shared-cycle-replay-evidence --output target/shared-cycle-replay-verification.csv
```
