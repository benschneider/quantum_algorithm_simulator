# Widening the Sycamore strip at fixed depth

We held rows 3–6 and the right edge at column 7, then added columns on the left. Each new patch contains the previous patch and all its gates, plus the gates involving the new column. We kept all 81 moments of the published seed-0 circuit. Each patch is an independent circuit on the induced grid. Edges leaving its boundary are omitted. [Source and wire order](published_slice.md)

We simulated the patches with complex128 Cirq and scored every output. In the MPS experiment each column was one site. The evolution bond was capped at 192, then the state was compressed to bond 32 for sampling. Both gate schedules visit cuts in the same order. The paired kernel applies up to two disjoint gates across a cut before one SVD. We computed expected linear XEB directly from both probability distributions, so no shot noise enters these results. [Gate schedules](strip_gate_pairs.md) · [Width probe](strip_width.py)

Each cell below gives **one gate / paired**, in the same cut order. Peak RSS covers both schedules and the independent reference in a fresh process for each width. [Raw data, cut spectra and timings](strip_width.json)

| Wires | Gates | Evolve | Final squared overlap | Final expected XEB | Peak RSS |
|---:|---:|---:|---:|---:|---:|
| 16 | 1,076 | 1.01 / 0.60 s | 0.314203 / 0.344183 | +0.324388 / +0.360192 | 230 MiB |
| 20 | 1,345 | 8.18 / 7.12 s | 0.00255039 / 0.00746086 | +0.003558 / +0.008645 | 411 MiB |
| 24 | 1,604 | 21.16 / 293.18 s | 2.26153e-07 / 1.29228e-06 | -0.000224 / -0.000407 | 1,995 MiB |

The sixth column introduces a 12-wire versus 12-wire cut. Before final compression, pairing gave 0.0000392 squared overlap at 24 wires, up from 0.00000652 with gate-by-gate compression. Both lost further overlap during readout compression. Expected XEB at 24 wires was close to zero across all 16,777,216 outputs. At this width full pairing also took almost fourteen times longer than gate-by-gate evolution.

## Distinguishing storage capacity from evolution error

For each cut through the ideal final state, we computed the eigenvalues of its reduced density matrix. The sum of the largest 32 is an upper bound on squared overlap for **any** MPS of bond 32 crossing that cut. Taking the smallest such bound across all cuts gives a ceiling. We also compressed the known ideal state with a left-to-right tensor-train sweep to get an attainable final-state overlap. This calculation requires the reference state and serves only as a diagnostic.

| Wires | Largest cut dimension | Rank-192 overlap ceiling | Rank-32 overlap ceiling | Attained rank-32 overlap from the ideal state | Its expected XEB |
|---:|---:|---:|---:|---:|---:|
| 16 | 256 | 98.69% | 37.44% | 37.4355% | +0.390899 |
| 20 | 256 | 82.66% | 17.76% | 5.1959% | +0.059509 |
| 24 | 4,096 | 16.25% | 3.00% | 0.4243% | +0.004901 |

The 24-wire central cut retains only 16.25% of the ideal squared Schmidt weight at rank 192. Its neighboring interior cuts retain about 77.0%. The exact state's compressed rank-32 representation still exceeds 0.002 expected XEB on this patch. Finding that state from gates under a small budget is the open part.

A separate paired rank-32 pilot required 1.92 s at 24 wires. It detected substantial truncation on all three interior cuts starting at moment 15. Their summed local discarded weights were 3.79, 4.29 and 3.90, respectively. The center ranked first, but this pilot signal understated how different the exact cut spectra were. The sums count losses in a changing approximate state and can exceed one.

## Choosing pairs from live tensor dimensions

We added two optional schedules to the research MPS. Both start from the same cut ordering. For a candidate crossing, the reduced SVD dimensions are bounded by the two outer site extents and four times the incoming bond for a single gate, or sixteen times for a pair. The strict schedule (`cost-paired`) prices a rectangular SVD as rows × columns × min(rows, columns). It pairs when one combined SVD costs at most the sum of two individual SVDs. The second schedule (`rank-paired`) also pairs when the combined SVD cannot enlarge the short dimension compared with the first individual update. It makes the choice using the current tensor shapes and the retained bond cap. [Kernel](strip_mps.py)

| Wires | Schedule | SVDs | Evolve | Final squared overlap | Expected XEB |
|---:|---|---:|---:|---:|---:|
| 16 | cost-paired | 48 | 0.64 s | 0.344183 | +0.360192 |
| 16 | rank-paired | 30 | 0.63 s | 0.344183 | +0.360192 |
| 20 | cost-paired | 74 | 8.15 s | 0.00255039 | +0.003558 |
| 20 | rank-paired | 40 | 8.19 s | 0.00746086 | +0.008645 |
| 24 | cost-paired | 92 | 19.23 s | 2.26153e-07 | -0.000224 |
| 24 | rank-paired | 58 | 19.41 s | 4.24302e-07 | -0.000119 |

The strict rule gave up the 20-wire paired overlap. Allowing the same short dimension recovered it. At 24 wires, selectively pairing took about 19 seconds, compared with 293 seconds for always pairing and 21 seconds for individual gates. Its final overlap was between those two schedules. These single-run timings include some concurrent independent runs, and the scoring and exact-reference creation times are excluded.

On the original 53-wire, 20-cycle circuit at bond 32, the strict schedule took 19.18 s and scored +0.000207 on the published slice. The short-dimension rule took 19.15 s, used 511 MiB peak RSS, and scored −0.000948. Both scores are close to zero. These runs did not generate shots or measure unrestricted XEB. The scheduling choices are experimental. [Full-width measurements](strip_width_full.json)

## Three neighboring blocks at the same tensor budget

We also tested whether another representation could store a better **final** state. Three blocks of eight wires each were joined by a Tucker core, which shares a coefficient tensor across the three blocks. Each block used its own compressed basis. We supplied the ideal state and scored the resulting normalized approximation on every output. No Tucker evolution was implemented.

| Stored tensor budget | Column-MPS squared overlap / XEB | Three-block squared overlap / XEB at exactly the same bytes |
|---:|---:|---:|
| 794,624 bytes | 0.004243 / 0.004901 | 0.004660 / 0.005507 |
| 20,455,424 bytes | 0.119603 / 0.121115 | 0.091105 / 0.093188 |

The slight Tucker advantage at the lower budget reversed at the higher one. Allowing Tucker to underspend and choose more balanced ranks gave 0.095302 overlap at the higher budget. A larger opportunity lies in evolution. At the same 20,455,424 stored bytes, the MPS compressed from the ideal state retained 11.96% squared overlap, while the fully paired MPS evolved from gates retained only 0.00392% before final readout compression. These comparisons use one compression sweep and do not establish the optimal approximation in either format. [Raw results and rank bounds](three_block_capacity.json) · [Three-block experiment](three_block_capacity.py)

## Reproduction

Run each width in a separate process with the source and environment in the [reference instructions](published_slice.md). RSS includes the reference state, all cut spectra, both evolutions and full probability scoring. The evolved and final tensor byte counts in the raw report cover only the stored MPS tensors. Runtime numbers refer to one run on the local ARM machine with one BLAS thread.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 4 5 6
do
  python strip_width.py SOURCE.py --columns "$n" --schedules by-cut paired cost-paired rank-paired
  python strip_width.py SOURCE.py --columns "$n" --pilot-only
done
python three_block_capacity.py SOURCE.py
python strip_full.py SOURCE.py probs.tar.bz2 --schedule rank-paired --sampling-budget-seconds 0
python -m unittest test_strip_width test_three_block_capacity test_strip_mps
```

Short-window tests separated error accumulated inside the temporary state from error caused by compressing it. [Variational refinement and exact window operators](strip_window.md)
