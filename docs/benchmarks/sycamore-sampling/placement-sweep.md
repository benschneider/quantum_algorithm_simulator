# Where to attach the next layer

We tested whether pricing each output pair separately improves the contraction order for one complex amplitude of the 53-qubit Sycamore circuit. The previous four-choice rule still won at step 53. At the next mixing layer, step 57, the independent search won. Applying a gate to an existing wire gives several valid ways to contract the tensors. A better local price did not reliably predict the cost after the whole tree was sliced again.

| Prefix and candidate | Slices | Modeled complex multiplications | Score after optional caching |
|---|---:|---:|---:|
| 53, selected from four endpoint patterns | 32,768 | 388 trillion | 1.018 quadrillion |
| 53, best of four placements priced using the step-49 cuts | 32,768 | 397 trillion | 1.026 quadrillion |
| 53, best of seven placements along the branches or at their junction | 65,536 | 752 trillion | 1.437 quadrillion |
| 53, restrict the step-57 order to the shorter prefix | 131,072 | 1,687 trillion | 3.539 quadrillion |
| 57, independent search | 131,072 | 1,715 trillion | 3.326 quadrillion |
| 57, four additional placements priced using the step-53 cuts | 262,144 | 4,879 trillion | 10.093 quadrillion |

The score counts complex multiplications plus 64 times intermediate entries written and subtracts the savings from one cacheable subtree. All admitted orders fit 1,050 MiB of modeled live tensors including that cache. Each of the four additional step-57 masks gave the same table values. The independent tree also beat the original four endpoint patterns there. The alternative numerical order used for the step-53 Cirq control illustrates the tradeoff: it reduces the multiplication estimate from 388 to 296 trillion but raises intermediate writes from 9.87 to 12.69 trillion entries. Its combined score is higher. [Earlier four-pattern experiment](cross-slice-reuse.md) · [Endpoint search](graft_orientations.py) · [Junction search](graft_junctions.py)

Pricing endpoints with the incumbent step-53 cuts gave a further four masks at step 53. The best still scored 1.026 quadrillion. The two proxy searches together took 2.23 seconds before the eight full cut searches. We also tried changing the cuts directly. Of 1,560 possible restorations or exchanges examined at step 53, 146 fitted the budget; 21 local reorderings also left the incumbent ahead. At step 57, exchanging cuts reduced the score by just 0.30%. We kept the original orders for the numerical comparison. [Cut exchange experiment](exchange_cuts.py)

Deleting the later gate tensors and suppressing empty branches gave an independent control. Restricting the archived step-81 tree to step 53 or 57 found no admissible candidate within the same cut search. Restricting the step-53 or step-57 order to step 49 also lost to the saved step-49 order. These results describe particular searches and comparison budgets. [Prefix restriction](restrict_prefix_tree.py)

## Measured slice contributions

At step 57, eight evenly spaced assignments on the selected order took 9.92 s with one worker, at 2,643 MiB peak worker RSS. A separate run constructed all gate tensors from the published Cirq circuit and changed the contraction order. Its eight nonzero complex contributions agreed to within 8.90e−14 relative error at 3,163 MiB peak worker RSS. This is partial coverage of a 131,072-slice sum. [Selected step-57 order](selected-step57-tree.json)

The worker comparison used the same four evenly spaced assignments per prefix in each fresh process, with BLAS thread limits set before startup. Times cover numerical contraction; RAM is the OS worker high-water mark. The guard polled combined parent and worker RSS every 25 ms against 4 GiB. These are two runs per cell on an Apple M1 Max. Values from different thread counts can differ at floating-point roundoff. [Per-run data and reference values](placement-sweep-results.json)

| Prefix | BLAS thread limit | Time for four contributions, seconds | Peak RSS, MiB |
|---|---:|---:|---:|
| 53 | 1 | 6.66 / 6.19 | 3,052 |
| 53 | 2 | 4.96 / 5.08 | 3,051 |
| 53 | 4 | 4.91 / 4.97 | 3,052 |
| 53 | 8 | 4.89 / 4.88 | 3,052 |
| 57 | 1 | 4.74 / 4.72 | 2,656 |
| 57 | 2 | 3.62 / 3.65 | 2,661 |
| 57 | 4 | 3.64 / 3.64 | 2,660 |
| 57 | 8 | 3.61 / 3.60 | 2,662 |

Across both prefixes and all four thread settings, the largest relative error against the separately contracted Cirq reference was 7.42e-14.

## Resumable step-53 calculation

We started summing the 32,768 slices in their original order. The runner stopped after 24 slices, closed the journal, then reopened it and stopped at 128. The first 24 records were byte-identical after the restart. The journal contains exactly one record for every index from 0 through 127. Six contributions (0, 23, 24, 63, 95 and 127) were recalculated using the published Cirq gates and a different numerical order. The largest relative difference was 9.3e-14. The runner reports completed slice counts until it has the full sum. [Checkpoint](step53-prefix.jsonl)

Those 128 slices consumed 148.87 numerical seconds with two workers. Sustaining that rate would put a full step-53 amplitude at about 10.6 hours. This is a projection for one output. The 128 slices alone do not determine its amplitude or probability. The journal is tied to the original circuit and contraction order by hashes. To resume from this snapshot, copy it to a local working file and raise the absolute target:

```sh
cp step53-prefix.jsonl /tmp/my-sycamore-step53.jsonl
python reselected_amplitude.py 53 /tmp/my-sycamore-step53.jsonl --plan prefix-warm-step53-tree.json --threads 2 --through-slices 256
```

## Reproduction

From this directory, with the numerical environment in [the original experiment](next_amplitude_search.md):

```sh
python graft_orientations.py 49 53 --later-plan prefix-warm-step53-tree.json
python graft_junctions.py --output /tmp/junctions.json
python exchange_cuts.py --output /tmp/step53-exchanged.json
python restrict_prefix_tree.py 53 57 --earlier-plan prefix-warm-step53-tree.json --deeper-plan selected-step57-tree.json --output /tmp/restricted.json
python slice_cache_bench.py 57 fresh --plan selected-step57-tree.json --spread --count 8 --reference /path/to/circuit_n53_m20_s0_e0_pABCDCDAB.py
python slice_cache_bench.py 53 fresh --plan prefix-warm-step53-tree.json --spread --count 4 --threads 2
```

## Packing the inputs to a contraction

On one instrumented slice at step 53, reshaping tensor operands copied 4.36 GiB in total and took 1.10 s, while matrix products took 0.73 s. The largest input repack was 512 MiB. Packing smaller groups of rows before each matrix product reduced the measured process peak. Each table row covers two contributions, the first and last assignments in the same saved order, with two native BLAS workers on the M1 Max. Times are single runs and process peaks are OS high-water marks. The independent Cirq controls check the individual contributions.

| Step | Ordinary, seconds | 16 MiB tiles, seconds | Peak RSS, ordinary / tiled |
|---:|---:|---:|---:|
| 53 | 2.712 | 2.694 | 3,051 / 2,229 MiB |
| 57 | 2.022 | 2.032 | 2,659 / 1,831 MiB |

The measured improvement is about 0.8 GiB of process memory on both prefixes. The elapsed times were similar in this pilot. This option belongs to the offline NumPy contractor. The exact-amplitude checkpoint still has 128 of its 32,768 contributions. [Matched runs, profiles and Cirq differences](packing-probe.json) · [Tiled contraction](tiled_contraction.py)

To repeat the tiled step-53 pilot, run `python slice_cache_bench.py 53 fresh --plan prefix-warm-step53-tree.json --threads 2 --spread --count 2 --tile-mib 16` in this directory. Omit `--tile-mib 16` for the ordinary contraction.
