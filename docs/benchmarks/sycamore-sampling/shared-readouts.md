# Sharing the work between Sycamore readouts

Pan and Zhang showed how to reuse the expensive part of a tensor contraction across many output bitstrings. Their first Sycamore experiment fixed some output bits. A later experiment by Pan, Chen and Zhang produced a million uncorrelated full-width strings from an approximate state with reported fidelity about 0.0037, using 512 GPUs for about 15 hours. These are different sampling tasks. [Fixed-bit experiment](https://arxiv.org/abs/2103.03074) · [Full-width sampling](https://arxiv.org/abs/2111.03011)

In the editor a student might ask for the joint distribution of just two wires. We adapted the sharing idea to that query. The four numbers are the probabilities of 00, 01, 10 and 11, summed over the other 51 outputs. One method fixes the two bits and contracts four times using one reusable order. The other carries both output indices through one contraction. Both start with the same gates in the pair's backward causal cone and the same seeded order-search settings.

## Calibrated 53-wire circuit, seed 0

| Step | Wires | Four outcomes separately | All outcomes together | Estimated live tensors, separate / together |
|---:|---|---:|---:|---:|
| 16 | q28, q29 | 0.76 ms | 0.23 ms | 3.3 / 3.6 KiB |
| 43 | q28, q29 | 3.14 ms | 0.75 ms | 268 / 137 KiB |
| 44 | q28, q29 | 3.02 ms | 0.94 ms | 268 / 137 KiB |
| 46 | q28, q29 | 3.17 ms | 0.78 ms | 268 / 137 KiB |
| 43 | q27, q52 | 5.84 ms | 12.73 ms | 642 / 712 KiB |
| 48 | q28, q29 | declined | declined | exceeded limits |
| 58, 81 | q50, q52 | declined | declined | exceeded limits |

Times are median execution times over three repetitions with single-threaded BLAS. Planning plus one execution at step 43 took 34.7 / 30.4 ms for q28 and q29, and 68.9 / 91.9 ms for q27 and q52. A tree was eligible only at ≤1 MiB of estimated live complex128 tensors and ≤25 million modeled multiplications for the whole four-entry table. These are limits on the chosen numerical plan. The Python process peaked at 279 MiB for the full sweep including references. The search stopped before allocating oversized tensors. [Raw timings, plans and probabilities](joint_outputs.json)

Each accepted distribution was checked against a separate calculation of three observables using the raw gates and their inverses. The largest absolute error across the 20 probabilities was 1.73 × 10⁻¹⁵. For example, at step 43, conditioning on q28 being 0 gives P(q29=1) = 0.522721673. Conditioning on q28 being 1 gives 0.522393218. Computing the two wire averages alone loses this distinction.

The lower modeled multiplication count picked the faster execution method in all five admitted cases, including the distant pair. Planning dominates many one-off reads. This small experiment motivates reusing a plan across repeated queries of the same topology and comparing the costs of keeping output indices open against fixing them. We have yet to verify a practical chain of conditionals for all 53 wires at full depth. A different next test would score a batch of independently chosen full-width bitstrings by caching contractions they share. That would directly help evaluate the simulator’s own draws. [Multi-tensor contraction for XEB verification](https://arxiv.org/abs/2108.05665) For that target Kalachev and colleagues also give an alternative based on retaining selected contraction paths and controlling fidelity in rejection sampling. [Bounded-fidelity sampling](https://arxiv.org/abs/2112.15083)

To reproduce with Cirq, NumPy and cotengra, use the pinned circuit described in the [benchmark setup](README.md).

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python joint_outputs.py circuit_n53_m20_s0_e0_pABCDCDAB.py
```

## Reordering after each cut

We also tried adapting the order after slicing, using local subtree searches as in Gray and Kourtis. At each target depth we chose the pair whose two backward histories together contain the fewest two-wire gates. This uses the circuit before looking at the probability values. We tried up to eight search seeds and eight cuts per seed, stopping on the first admissible plan. [Contraction-order research](https://doi.org/10.22331/q-2021-03-15-410) · [Search and independent checks](joint_refinement.py)

At step 50 the selected q28/q52 pair has 69 two-wire gates in its history. After 1.96 s of planning, eight slices returned the whole table in 22 ms, with 585 KiB of estimated live tensors and 19.6 million modeled multiplications. In 00, 01, 10, 11 order the probabilities are 0.250747441, 0.248062342, 0.252001049 and 0.249189168. All four agreed with independently contracted raw Pauli observables within 1.67 × 10⁻¹⁵. At step 58 the selected pair was q0/q1. The search found trees that fit in memory, but none of those tested met the original 25-million-work limit. [Results at the original limits](joint_refinement.json)

Raising just the work allowance from 25 million to 500 million recovered q0/q1 at step 58. Planning took 13.60 s. Summing all 256 slices took 0.84 s, with **524 KiB** of estimated live tensors. The Python worker reached 229 MiB peak RSS through the readout and 619 MiB including the independent reference. The four probabilities were 0.249587815, 0.249949179, 0.249884306 and 0.250578700. Independent raw gate and inverse-gate calculations for Z₀, Z₁ and Z₀Z₁ agreed within 2.56 × 10⁻¹⁵ and used up to 144.1 MiB of estimated tensors for verification. This pair demonstrates a useful memory/time tradeoff for an exact local readout. [Step 58 results and reference costs](joint_refinement_more_work.json)

At steps 59 and 62 the same rule selected q50/q52. No tested order for that pair met the 1 MiB tensor and 500-million multiplication limits. The smallest tested orders called for about 512 MiB. This measures the bounded search on that pair. [Later-depth plans](joint_refinement_later.json)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python joint_refinement.py SOURCE.py
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python joint_refinement.py SOURCE.py --steps 58 --work 500000000
```
