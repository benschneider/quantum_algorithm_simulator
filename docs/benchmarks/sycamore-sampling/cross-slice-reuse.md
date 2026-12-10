# Extending a contraction order across circuit steps

On the published 53-wire seed-0 circuit, the best step-53 order we found started with the order for step 49. Those two amplitude networks share 258 gate tensors by connectivity. Another 23 disjoint two-wire gates change the output boundary. The planner attaches these gates to the old tree, tries four ways to choose their endpoints, and searches again for cuts. It keeps the fresh order as a candidate. Every evaluation uses the gate values and output boundary for the requested step. This experiment uses the offline complex128 simulator and the published gate angles. [Planner](extend_prefix_tree.py) · [Earlier complete calculation through step 52](restore-cuts.md)

| Step-53 order | Slices for one all-zero amplitude | Complex multiplications | Intermediate entries written | Modeled live tensors before caching | Score reduction from one cached tensor |
|---|---:|---:|---:|---:|---:|
| Fresh search, archived for this comparison | 131,072 | 2,104 trillion | 15.77 trillion | 640 MiB | 18.46% |
| Extend step 49, best of four endpoint choices | 32,768 | 388 trillion | 9.87 trillion | 1,024 MiB | 0.22% |

The score charges one unit per complex multiplication and 64 per intermediate entry written. With optional reuse, the best extended tree costs 1.018 quadrillion units versus 2.538 quadrillion for the fresh tree. The independently searched tree in an earlier experiment was better than today's fresh control at 707 trillion multiplications. Its cut order was not archived. The extension improves that earlier arithmetic estimate by 45%. A new search can find different trees even with the supplied optimizer seed. We saved both [fresh](slice-cache-step53-tree.json) and [extended](prefix-warm-step53-tree.json) orders for replay. [Earlier search](manuscript-leads.md)

## How much numerical work repeats?

A subtree value depends on every sliced index present in its original inputs, including indices contracted inside it. We form a key from those assignments, group slices by key, and keep one tensor until the key changes. The planner tests each internal node against a 64 MiB cache allowance and a 1,050 MiB combined modeled tensor allowance. A second calculation counts how much work could be saved by storing every distinct intermediate for free on the same fixed tree. These are bounds for this form of reuse. New orders, earlier summation, or tensor identities can change the arithmetic. [Cost model](slice_cache_plan.py) · [Executor](slice_cache_eval.py)

| Saved order | Full slice count | Distinct keys for chosen subtree | Cached tensor | Modeled score saved | Ideal saving with unlimited memoization |
|---|---:|---:|---:|---:|---:|
| Step 45 | 64 | 2 | 16 MiB | 0.77% | 1.59% |
| Step 49 | 2,048 | 16 | 16 MiB | 0.25% | 8.30% |
| Step 53, fresh | 131,072 | 8,192 | 64 MiB | 18.46% | 41.67% |

## Numerical measurements

Runs used one numerical worker on an Apple M1 Max, in fresh processes. Times cover slice evaluation and cache bookkeeping. Peak RSS is the worker's OS high-water mark. A parent also polled combined parent and worker RSS every 25 ms with a 4 GiB stop threshold. The numbers describe individual runs. At step 53 we ran the cache first on key 0 and last on key 8,191 to alternate the timing order.

| Real calculation | Fresh | Reuse | Peak worker RSS, fresh / reuse |
|---|---:|---:|---:|
| Step 45, complete amplitude (64 slices) | 48.01 s | 48.32 s | 1,267 / 1,287 MiB |
| Step 49, four matched assignments | 6.96 s | 7.05 s | 2,851 / 2,870 MiB |
| Step 53, fresh order, all 16 assignments for key 0 | 13.47 s | 11.15 s | 1,771 / 1,835 MiB |
| Step 53, fresh order, all 16 assignments for key 8,191 | 13.48 s | 11.08 s | 1,774 / 1,835 MiB |
| Step 53, extended order, four matched assignments | 6.32 s | 6.03 s | 3,050 / 3,052 MiB |

A separate spread of 12 evenly spaced assignments on the extended tree took 17.82 s, with 3,055 MiB peak worker RSS (3,077 MiB sampled with its parent). At that rate all 32,768 slices would take about 13.5 hours for a single amplitude on this worker. That extrapolation excludes setup and assumes sustained throughput; the complete sum and independent sampling remain open.

The two groups at step 53 each saved 15 subtree evaluations and finished 17–18% sooner. The extended order has much less duplicated work available to eliminate. Its four-assignment pilot had only two hits. At steps 45 and 49, retaining a 16 MiB tensor gave no measured gain. These results favor scoring the *whole calculation* over maximizing the cache hit rate.

## Accuracy and scope

- At step 45, the complete sum was −6.924781342141543e−9 + 4.387093027045190e−9 i in both runs. It matched the archived full result exactly and the published-Cirq construction within 5.19e−14 relative error. At step 49, all four slices matched their journal entries exactly.
- At step 53, the fresh and cached evaluations gave identical complex contributions for every assignment tested on the same order. All 16 contributions in key 0 agreed with an independent construction of the gates from the published Cirq circuit and a different contraction order to within 2.53e−14 relative error. Their coherent partial sum agreed to 1.54e−14. On the extended order, the 12 evenly spaced contributions also agreed with an independently reordered Cirq calculation (maximum relative error 6.19e-14). The four ordinary extended-order contributions agreed with their Cirq reference to within 6.21e−14.
- The fresh and extended orders cut different indices. To compare equivalent quantities directly we fixed the union of their 32 cut indices to four matched assignments. All four contributions were nonzero and agreed between the fresh editor network and reordered extended Cirq network to within 7.80e−14 relative error. No extrapolation from partial sums was used to infer an amplitude, a probability or a sample.

[Per-assignment results and memory measurements](cross-slice-results.json) · [Published Cirq circuit and reference procedure](next_amplitude_search.md)

## Reproduction

Use the numerical environment listed in [the benchmark suite](README.md). From this directory:

```sh
python -m unittest test_slice_cache_plan test_slice_cache_eval test_extend_prefix_tree
python slice_cache_plan.py 53
python extend_prefix_tree.py --output /tmp/new-step53-tree.json
python slice_cache_bench.py 45 reuse --count 64
python slice_cache_bench.py 53 fresh --group 0
python slice_cache_bench.py 53 reuse --group 0
python slice_cache_bench.py 53 fresh --group 0 --reference /path/to/circuit_n53_m20_s0_e0_pABCDCDAB.py
python slice_cache_bench.py 53 fresh --plan53 prefix-warm-step53-tree.json --spread --count 12
python slice_cache_bench.py 53 fresh --common-cuts prefix-warm-step53-tree.json
python slice_cache_bench.py 53 fresh --plan53 prefix-warm-step53-tree.json --common-cuts slice-cache-step53-tree.json --reference /path/to/circuit_n53_m20_s0_e0_pABCDCDAB.py
```
