# Reusing block plans as parameters change

December 5, 2026. A parameter sweep can use the same contraction order repeatedly. The [internal index reduction](pinned-axes.md) also shows why gate names alone are insufficient to identify those orders. Moving a rotation through zero can change which internal edges are fixed. This experiment reuses the search decision separately at each stage, after rebuilding the numerical network for that stage.

## What is reusable

The [record](../../../crates/quantsim_core/src/core/compact/blocks/plan/memo.rs) stores an ordered layout, a description of the query set, the budget and the decision. The decision is an immutable merge plan with its estimated peak, or a rejection with its reason and any estimated work spent. The key compares every leaf mask and its ordered edge IDs, the pass, work already spent, fallback estimate, full batch length and distinct query patterns on the varying bits. It uses exact comparisons. A complete cube needs only its varying bit mask, total batch length and cube flag. For irregular batches the sorted distinct patterns are stored with fixed bits cleared.

Every candidate merge depends on the layout, the pass and batch size. For a projected mask M, the number of distinct requested keys is the cardinality of the unique patterns masked by M. Ignoring common fixed bits preserves this count. Query ordering and duplicate multiplicities can vary while the unique patterns and total batch length stay fixed. The probe budget, scores, cache decisions and stopping point therefore match as well. Changing any key field requires a new search. The existing broader record for wholly structural failures remains independent.

Each public call rebuilds the gate tensors, output remapping and internal constraints for the stages it reaches. On a hit, evaluation runs the saved merges on the current tensors with the actual requested addresses. No amplitudes, phases, numerical intermediates or samples are reused. On a cost rejection the next stage receives the same estimated charge as before. The original, mapped and constrained stages each retain one eligible decision per calling thread. Other threads plan independently. Each record has a 96 KiB array payload cap, including key storage, merges and their reserved axis capacities. Oversized plans are used once without replacing the record. The three records have a combined 288 KiB cap, in addition to the previous 26 KiB structural record. Fixed metadata, allocator overhead and transient allocations are outside these bounds.

## Runtime and memory

Each worker process handles a sequence of fresh circuits. The first call uses the initial circuit, repeat uses a fresh copy, angle adds 0.13 radians to a central Ry, reversed uses the same changed circuit with reversed addresses, and changed replaces one address. The remaining frames reset the angle to zero, insert a CNOT near the central gate, and restore the initial inputs. The 4,096-query sequence ends after the angle update. Seed 53 is an original mixed fixture. The others are shuffled. Each initial circuit has 22 wires and 324 gates. The first three 256-query fixtures exercise original, mapped and constrained block plans. Seed 1400 and the 4,096-query batch use compact evolution.

The table gives before / after, median milliseconds across four alternating fresh-process pairs per worker count on an Apple M1 Max, release Rust 1.99.1, checkout based on d845f84. Lookups include selection and execution. Parsing the new circuit, serializing and sampling are outside the timer. Peak is the maximum process high-water mark over the entire sequence, in MiB. The orders and retained KiB columns describe the first call in the candidate. Repeated and changed-angle calls reuse all of those decisions. [All frames](repeated-blocks.csv) · [Per-pass trace](repeated-blocks-trace.csv)

| Seed | Queries | Workers | Method | Orders | Retained KiB | First | Repeat | Angle | Reversed | Changed address | Peak MiB |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 53 | 256 | 1 | Blocks | 22 | 14.9 | 41.9 / 41.9 | 39.3 / 38.3 | 39.2 / 38.3 | 39.3 / 38.3 | 39.6 / 39.2 | 42.4 / 42.1 |
| 53 | 256 | 4 | Blocks | 22 | 14.9 | 12.6 / 12.7 | 11.7 / 10.7 | 11.6 / 10.7 | 11.7 / 10.6 | 11.6 / 11.6 | 47.5 / 47.2 |
| 1209 | 256 | 1 | Blocks | 168 | 21.5 | 169.6 / 170.0 | 167.8 / 159.3 | 168.2 / 159.2 | 167.8 / 159.4 | 167.3 / 167.4 | 48.8 / 47.1 |
| 1209 | 256 | 4 | Blocks | 168 | 21.5 | 56.7 / 57.2 | 55.7 / 47.5 | 55.6 / 47.4 | 55.6 / 47.4 | 55.2 / 55.3 | 60.2 / 56.8 |
| 1420 | 256 | 1 | Blocks | 155 | 26.3 | 71.6 / 72.0 | 69.9 / 62.2 | 69.8 / 62.0 | 69.6 / 62.0 | 69.7 / 69.5 | 33.4 / 35.3 |
| 1420 | 256 | 4 | Blocks | 155 | 26.3 | 25.7 / 26.0 | 24.9 / 17.1 | 24.9 / 17.1 | 25.0 / 17.1 | 24.9 / 25.1 | 43.8 / 38.8 |
| 1400 | 256 | 1 | Compact | 234 | 18.5 | 522.3 / 522.6 | 511.5 / 499.1 | 512.5 / 500.2 | 518.1 / 500.3 | 512.5 / 513.3 | 128.4 / 128.5 |
| 1400 | 256 | 4 | Compact | 234 | 18.5 | 182.6 / 182.7 | 161.7 / 148.6 | 161.7 / 149.1 | 162.7 / 148.9 | 161.3 / 160.4 | 129.1 / 129.1 |
| 1420 | 4096 | 1 | Compact | 250 | 198.1 | 570.1 / 569.0 | 557.1 / 535.6 | 556.5 / 536.4 | — | — | 130.6 / 131.0 |
| 1420 | 4096 | 4 | Compact | 250 | 198.1 | 190.4 / 194.6 | 178.2 / 164.8 | 178.6 / 165.3 | — | — | 133.3 / 131.6 |

At four workers the changed-angle frame saves about 0.9, 8.2 and 7.8 ms on the original, mapped and constrained block plans. Avoiding the search also helps compact evolution on the two costly fallbacks, where most time remains in the numerical solve. The first calls show little change in the 256-query cases. On the 4,096-query fixture the first call took 4.2 ms longer with four workers. The record retains 198.1 KiB for that fixture. Peak RSS is dominated by the numerical solver and varies across runs. The benefit depends on matching queries reaching the same calling thread.

## Invalidation and verification

The trace records no new orders on the repeat, angle update or reversed queries. Replacing one address triggers a new search on each reached pass. The [support test](repeated-blocks-support.csv) appends Ry(0) to wire 18 of seed 1420, repeats, changes the angle to 0.13, and restores zero. The wire was selected by screening the 22 output wires for a change confined to the constrained network. The [trace](repeated-blocks-support-trace.csv) shows that only the last stage needs to replan across the zero crossing. This exercises a numerical constraint changing while the first two network layouts stay the same.

Fresh Qulacs 0.6.14 runs supplied all requested complex amplitudes in the [verification sequences](repeated-blocks-verified.csv) and support test. Across 39 frames, all 21,504 queried values matched the previous Quantsim build byte for byte, including phases, ordering and duplicates across frames. Each angle update produced new amplitude values and restoring the inputs restored the initial values. Across those frames the 29,952 ordered shots from the authored grouped sampler matched at four workers, using 256 shots each at seeds 42, 159 and 1027. Timed sequences also verified identical output bytes at one and four workers. The independent Qulacs error is unchanged.

413 native core tests passed. Memo tests cover actual plan identity, changes of fixed bits, reordering, multiplicities, irregular versus complete sets, bit 127, topology and mask changes, count, prior cost, budget, stage, oversized capacity and thread isolation. The preceding differential checks of 13,440 and 17,920 order attempts passed. Clippy retained the previous 18 warnings. WebAssembly in Node 22.16.0 compared repeated calls and shifting all Ry angles by 0.125 with a fresh module instance, then restored the original angles. Both seeds 1209 and 1420 matched exactly in these comparisons. The original 256 outputs agreed with Qulacs to within 6.81 × 10⁻¹⁸ and 7.23 × 10⁻¹⁸ respectively. Browser interaction and deployment were outside these checks.

## Replay

Apply the [reverse patch](repeated-blocks-baseline.patch) in a disposable copy. Build [the sequence worker](repeated_blocks.rs) in each copy. For tracing, build it in another candidate copy after applying the [instrumentation patch](repeated-blocks-trace.patch). The [history](block-history.md) lists the patches for earlier experiments. Run the independent checks in the NumPy and Qulacs environment.

```sh
bench=docs/benchmarks/mixed-boundary
mkdir -p /tmp/sequence-after
PYTHONPATH="$bench" python3 -c 'from run import build,HERE,Path;build(Path("/tmp/sequence-after"),HERE/"repeated_blocks.rs",("rayon",))'
python "$bench/compare_repeated_blocks.py" "$before" "$after"
python "$bench/compare_repeated_blocks.py" "$before" "$after" --verify
python "$bench/compare_repeated_blocks.py" "$before" "$after" --verify --support
RAYON_NUM_THREADS=4 python "$bench/trace_repeated_blocks.py" "$trace"
RAYON_NUM_THREADS=4 python "$bench/trace_repeated_blocks.py" "$trace" --support
python "$bench/check_output_boundary_web.py" 1209
python "$bench/check_output_boundary_web.py" 1420
```
