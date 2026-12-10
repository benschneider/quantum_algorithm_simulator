# Paying for intermediate tensors in exact contractions

On the published 53-wire seed-0 circuit, reorganizing a saved tree reduced the complete step-45 all-zero amplitude calculation from 377.31 s to 49.09 s. Both runs summed the same 64 slice assignments. The second evaluation agreed with the independent Cirq-matrix run to 5.19 × 10⁻¹⁴ relative error. These are local Python/cotengra research runs using one numeric worker. [Previous full calculation](next_amplitude_search.md) · [Matched timings and accuracy](contraction-traffic.json)

| Complete step-45 calculation | Numerical time | Peak process RSS |
|---|---:|---:|
| Saved tree, archived Cirq matrix run | 377.31 s | 3.09 GiB |
| Compose neighboring small operators | 201.69 s | 2.92 GiB |
| Search using multiplication and intermediate writes | 49.09 s | 1.23 GiB |

The first change combines two small operators that share an index before applying either to the large tensor. For two 4 × 4 operators sharing one wire, the composite acts on three wires. One 8 × 8 operation can do the work of two passes with almost the same arithmetic. The structural rule found 14 disjoint pairs at step 45 and 12 at step 49 with at least 4 MiB in the intermediate. It reduced modeled intermediate writes per slice from 14.74 to 10.24 GiB at step 45 and from 10.49 to 8.19 GiB at step 49. Changing the size threshold affects which pairs qualify.

The second change uses cotengra's existing subtree search. It prices each order by complex multiplications plus a weight times the number of intermediate entries written. It starts with the original sliced tree, independently of the pair-fusion experiment. Search settings are identical for all four weights (seed 311, eight-leaf subtrees, 256 iterations); zero optimizes arithmetic alone. The score counts logical tensor entries. Actual bytes transferred depend on packing, cache and library kernels.

| Weight per intermediate entry | Step 45, seconds/slice | Step 45, peak RSS | Step 49, seconds/slice | Step 49, peak RSS |
|---:|---:|---:|---:|---:|
| 0 | 4.617 | 2.95 GiB | 2.485 | 3.05 GiB |
| 2 | 1.782 | 2.93 GiB | 0.672 | 1.54 GiB |
| 16 | 0.949 | 2.37 GiB | 0.320 | 0.78 GiB |
| 64 | 0.761 | 1.23 GiB | 0.269 | 0.56 GiB |

Times in this table are medians of three matching slice assignments (first, middle and last, rounding the midpoint down) in one fresh process per depth and weight. The full run used the weight with the lowest step-45 median. Its search took under one second in the survey, outside the numerical timings. All surveyed slice values agreed with the original saved tree within 3.28 × 10⁻¹³ relative error. The archived full comparison spans separate sessions. For a same-session comparison, the original step-45 tree took 5.95 s median per slice, versus 3.51 s for pair fusion. At step 49 those medians were 4.16 and 2.86 s. The step-49 tree still has 32,768 slices; only the three reported assignments were evaluated here.

The subsequent [step-49 full contraction](restore-cuts.md) reselected the internal cuts and summed all 2,048 slices in 45 minutes 35 seconds.

## Transfer to other circuits

Two additional 18-wire circuits began in the same seeded dense state and applied 24 arbitrary complex two-wire unitary gates. One traversed a nearest-neighbor ring, and the other used seeded random pairs. Every one of the 262,144 output amplitudes per circuit was checked by separately applying the gates along their wire axes. The largest absolute error across methods was 5.66 × 10⁻¹⁸.

| Circuit | Given order | Compose pairs | Search weighted by writes | Extra planning, pairs / weighted search |
|---|---:|---:|---:|---:|
| Ring | 47.9 ms | 13.5 ms | 7.2 ms | 0.63 / 79.9 ms |
| Random pairs | 37.1 ms | 24.5 ms | 6.4 ms | 0.36 / 177.6 ms |

Here composing pairs wins for a single call including planning. Reusing the more expensive plan becomes worthwhile at about 13 ring evaluations or 10 random-pair evaluations versus repeated execution of the pair-fused plan. This assumes fixed topology and representative gate values. It gives a measurable criterion for a selector. These runs used the benchmark contractor. The Rust block planner already considers arithmetic and data movement when locally rearranging a tree; tuning it needs timings from its own kernels. [Rust planner](../../../crates/quantsim_core/src/core/compact/blocks/sliced/partition.rs)

## Reproduction

Use the Python environment described in the [saved-tree benchmark](next_amplitude_search.md). Run each heavy command in a fresh process, with one numerical worker and a 4 GiB process limit. The CLI prechecks modeled live tensors. For our runs a parent also monitored worker RSS. Use the three explicit slice indices for step 49 before attempting a full sum.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python pair_fusion.py 45 --mode fused --all
python pair_fusion.py 45 --mode traffic --write-weight 64 --all
python pair_fusion.py 49 --mode traffic --write-weight 64 --slices 0 16383 32767
python fusion_dense_control.py chain
python fusion_dense_control.py random
python -m unittest test_pair_fusion
```
