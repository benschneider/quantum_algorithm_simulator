# 500-qubit branching-tree readout under 5 GB

The previous automatic simulator hit its 5 GB allocation guard on every distinct tree fixture in both wire orders. With the conditional forest readout, all 168 automatic tree trials completed. The largest source ensemble in the sweep has 999 bits. At that setting, median retained simulator heap was 32,512 bytes in both orders. This is the measured operating point for this circuit family. [Entropy model and source recovery](tree-entropy.md) · [Native trials](tree_trials.csv)

## Time and memory

A timed trial authors the circuit, runs the automatic selector and evolves the state, looks up 64 full-width complex amplitudes, then takes one seeded batch. The previous build stopped before readout, so the tree comparison has no runtime ratio. Process RSS includes preparation, results and evidence formatting. Retained simulator heap is the difference in live requested heap between the end of circuit preparation and the moment the automatic state is returned. It excludes the authored circuit and includes all dynamic allocations held by the returned state.

| Generator bits | Wire order | 1 shot, ms | 16 shots, ms | 256 shots, ms | Retained state, bytes | Peak RSS at 256 shots, MB |
|---:|---|---:|---:|---:|---:|---:|
| 0 | Natural | 0.501 | 0.580 | 2.149 | 30,464 | 3.21 |
| 0 | Shuffled | 0.362 | 0.450 | 1.818 | 30,464 | 3.22 |
| 500 | Natural | 0.427 | 0.509 | 1.880 | 32,512 | 3.33 |
| 500 | Shuffled | 0.423 | 0.512 | 1.862 | 32,512 | 3.33 |
| 999 | Natural | 0.425 | 0.509 | 1.890 | 32,512 | 3.33 |
| 999 | Shuffled | 0.427 | 0.512 | 1.873 | 32,512 | 3.34 |

The 0-bit rows describe one deterministic circuit per order, with four process repetitions. The other rows are medians over three source masks and four repetitions each. A 0-bit ensemble can still specify an expensive circuit. The previous build also refused that deterministic input. Its peak RSS across the 14 distinct tree inputs reached 4.298–4.299 GB before the live-heap guard refused a further allocation. A separate replay of all 14 inputs with `TREE_TRACE_STAGES=1` confirmed every guard fired during evolution. Each failure is recorded once per distinct measured circuit and mask, without assigning that failure an elapsed readout time.

## Existing automatic routes

The same 500-qubit source masks and shot counts exercised the existing star and alternating-chain fast paths. Each measurement used 64 full-width lookup addresses. For every matched control, complete amplitude and shot outputs were byte-identical before and after.

| Circuit | Automatic route | 1 shot, before / after, ms | 16 shots, before / after, ms | 256 shots, before / after, ms | Retained state, before / after, bytes |
|---|---|---:|---:|---:|---:|
| Star | Grouped | 0.473 / 0.471 | 0.529 / 0.530 | 1.259 / 1.263 | 15,948 / 15,948 |
| Alternating chain | Paired-site MPS, two-weight readout | 0.622 / 0.631 | 0.683 / 0.701 | 1.684 / 1.713 | 86,970 / 86,970 |

## Fixtures and replay

The branching tree labels vertices in breadth-first order. Every vertex except the root joins its parent at index floor((i−1)/2). The terminal H layer acts on the odd-depth side. A fixed permutation seeded with 4517 changes the physical layout and maps the lookup addresses correspondingly. The outputs were compared at the same logical addresses in both layouts. The 64 queries comprise 32 unconstrained addresses and 32 generated on support. Seeded samples are checked independently in the native draw order of each layout. [Independent verification](tree-verification.csv)

The fixture starts with H on every input, then uses one optional Z per wire and one controlled quarter turn (positive or negative) per edge. Source entropy k enables the first k binary choices in sign-then-edge order. The other choices stay at zero (positive edge phase). The benchmark uses the first 999 bits, least-significant bit first within each byte, from masks 0, 1 and 2 of the earlier graph entropy benchmark. Each invocation runs in a fresh native process with one Rayon worker. The original 5 GB heap guard, large-allocation RSS check, external resident-set watchdog and OS peak RSS check are active. [Saved source masks](../cz-tableau-graphs.csv) · [Worker](src/bin/tree_readout.rs) · [Driver](tree_sweep.py)

The baseline used the working tree at commit `0dfe215` including the uncommitted star and alternating-chain readouts. Its core source, circuit catalog, build script and Cargo manifest were frozen before the forest implementation. The timed baseline executable had SHA-256 `87bd513e0ccb6bc4325896c460a1a8f8508d79b56fdbb2c384ce6301eb1f1657`. Build the same worker against each core snapshot for a matched replay. For a behavioral replay from the candidate checkout, take a separate copy and disable only the match arm that constructs `Terminal::Independent` in `crates/quantsim_core/src/core/grouped/phase_prefix.rs`. Leave `Layer::split_star`, `Leaves::new` and the paired-site sampler intact. Build the baseline worker in that copy, pass its absolute executable path as `--before`, and build the candidate worker in the original checkout. This reconstructs the earlier routing decisions on these fixtures. The recorded timings and SHA-256 above belong to the frozen pre-change binary. Use a fresh output path and evidence directory when rebuilding workers or changing inputs.

```sh
bench=docs/benchmarks/entropy-budget
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --bin tree_readout --bin tree_verify --target-dir target
python3 "$bench/tree_sweep.py" --before target/tree-build-before/release/tree_readout --after target/release/tree_readout --repeats 4 --results target/tree-replay.csv --evidence target/tree-replay
```
