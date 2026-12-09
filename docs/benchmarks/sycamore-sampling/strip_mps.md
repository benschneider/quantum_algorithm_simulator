# Does the sampler need the same bond capacity as the simulation?

We grouped the wires of each Sycamore column into one MPS site. Gates within a column then act exactly on that site's tensor. A gate crossing between columns can increase the shared bond dimension. The experiment varied the largest bond allowed during evolution, then compressed the final inter-column bonds to 32 for sampling. All runs used the published gates and angles. The Python research implementation runs on the CPU with one BLAS thread. [Original circuit data](https://doi.org/10.5061/dryad.k6t1rj8) · [Tensor-train decomposition](https://doi.org/10.1137/090752286)

## Control with every ideal amplitude known

The control kept the gates wholly inside the central 4 × 5 patch, across all 20 cycles. We computed all 1,048,576 ideal complex amplitudes with Cirq and evaluated the distribution mean of linear XEB directly. Squared overlap also checks the complex phases. Each row ended with exactly 520 KiB of column tensors. Time and peak process RSS are for evolution, before dense reference scoring. Each timing is a single run.

| Evolution bond → final bond | Evolution | Peak RSS | Final squared overlap | Final expected XEB |
|---|---:|---:|---:|---:|
| 32 → 32 | 1.02 s | 224 MiB | 0.00000122 | −0.000436 |
| 64 → 32 | 2.93 s | 257 MiB | 0.00000415 | −0.000560 |
| 128 → 32 | 10.14 s | 357 MiB | 0.0000652 | −0.000304 |
| 192 → 32 | 24.32 s | 500 MiB | 0.00250 | +0.002331 |
| 256 → 32 | 48.92 s | 666 MiB | 0.05196 | +0.059509 |

At bond 256 the patch can evolve exactly in this grouping. Compressing its independently computed Cirq state at the end gave the same squared overlap and XEB as evolving it exactly and then compressing. Keeping 32 components per cut throughout evolution lost correlations that the final 32-component representation could still hold. The tightest single-cut upper bound on squared overlap at bond 32 was 0.17757. That bound leaves room above the 0.05196 attained by the final compression sweep. [Evolution sweep](strip_readout.json) · [Final-state capacity](strip_capacity.json) · [One-wire and grouped controls](strip_validation.json)

A second implementation factored out wires untouched by each crossing gate before applying it to the two active wires. At evolution bond 256 this reduced the measured time from 48.92 to 17.65 s and peak RSS from 666 to 352 MiB. Both kernels matched every ideal amplitude within absolute tolerance 1e-12 before final compression. This comparison isolates a numerical optimization from the choice of bond dimension.

## Original 53-wire, 20-cycle circuit

The benchmark evolved all 2,833 one-wire gates and 430 two-wire gates of the unelided seed-0 instance. It read all 2,097,152 published amplitudes for one subset obtained by fixing 32 output wires to zero. Conditional XEB weights those outputs by their probability within the subset. Slice mass independently checks how likely the approximation thinks the subset is. Under the ideal circuit its mass is 2.32615 × 10⁻¹⁰. The shots in the table were drawn independently from the unrestricted approximate state using conditional Born probabilities.

| Representation | Evolution bond → final bond | Load and evolve | 1M draws and write | Peak process RSS | Slice mass / ideal | Conditional XEB |
|---|---:|---:|---:|---:|---:|---:|
| One wire per site, restore routing | 32 → 32 | 3.04 s | 12.95 s | 242 MiB | 86.4% | +0.000820 |
| Column sites, expanded update | 32 → 32 | 113.89 s | 47.84 s | 634 MiB | 0.89% | −0.000924 |
| Column sites, reduced update | 32 → 32 | 19.55 s | — | 502 MiB | 0.89% | −0.000924 |
| Column sites, reduced update | 64 → 32 | 168.49 s | — | 728 MiB | 20.0% | +0.001092 |

The one-wire RSS covers preparation and sampling. The grouped runs include verification of the published slice in their process peaks. At fixed bond 32, factoring out untouched wires gave 5.83× faster load and evolution. The two conditional XEB scores agreed within 1e-14. At bond 64 the conditional squared state overlap was 1.04 × 10⁻⁷ and the probability correlation was 0.000515. This single projection gives little evidence of agreement even though the assigned mass moved closer. The unrestricted million-shot XEB remains unknown. The grouped sampler also reproduced 8,192 seeded strings from a separate six-wire dense conditional-CDF calculation. [One-wire baseline](approx_sample_run.json) · [One-wire slice scores](published_slice.json) · [Grouped 32 → 32](strip_full_original32.json) · [Reduced update at 32](strip_full_reduced32.json) · [Grouped 64 → 32](strip_full_64_to_32.json)

## Reproduce

Use the source circuit and amplitude archive identified in the [published-slice check](published_slice.md). Run from this directory with NumPy, Cirq and psutil. The sampling harness hashes the complete shot stream and reports the byte count. Supply a new filename with `--shots-out` to keep the same stream for independent scoring.

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m unittest test_strip_mps test_mps_routing test_sparse_couplers xeb_test
python strip_validate.py SOURCE.py
python strip_capacity.py SOURCE.py
for cap in 32 64 128 192 256
do
  python strip_readout.py SOURCE.py --cap "$cap" --kernel expanded
done
python strip_readout.py SOURCE.py --cap 256 --kernel reduced
python strip_full.py SOURCE.py probs.tar.bz2 --evolution-cap 32 --kernel expanded --shots-out shots.txt
python strip_full.py SOURCE.py probs.tar.bz2 --evolution-cap 32 --kernel reduced --sampling-budget-seconds 0
python strip_full.py SOURCE.py probs.tar.bz2 --evolution-cap 64 --kernel reduced --sampling-budget-seconds 0
```

A follow-up experiment let the circuit allocate different caps to different cuts at the same tensor-storage budget. [Adaptive bond allocation and controls](strip_budget.md)
