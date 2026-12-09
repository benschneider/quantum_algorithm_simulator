# Allocating MPS bonds from a pilot run

Can a circuit tell us which cuts need more memory before an expensive simulation? We ran the same gates once at half the uniform evolution rank. Before truncating each crossing gate, the pilot recorded its squared singular values. For each cut and candidate rank, we summed how much additional weight that rank would have retained over all crossing gates. The planner then bought one rank at a time where that sum per extra byte of the two adjacent tensors was largest. This uses the circuit alone. Reference amplitudes and measurement strings enter only during scoring. [Planner](strip_budget.py)

The byte limit equals the complex128 tensor payload of the uniform-cap model, accounting for physical limits on the outer cuts. Each cut starts at the feasible half-rank and can grow to twice the uniform cap. This greedy policy estimates local losses along a different, cheaper trajectory. The estimate has no guarantee for the final state's fidelity. Temporary QR/SVD workspace and the reference scorer are additional allocations. The full-width runs retained their separate 4 GiB worker guard.

## Known control

Preparing two Bell pairs in adjacent sites and swapping their inner wires transfers both pairs across the same cut. Four Schmidt components of equal weight then cross that cut. At the uniform-rank-2 budget the pilot selected ranks (1, 4, 1). Both grouped update kernels reproduced every dense amplitude to 1e-12. The uniform rank-2 model achieved 0.5 squared overlap, as predicted by the four equal weights. Both fit the same 768-byte allowance. The adaptive state actually occupied 640 bytes and the uniform state 384 bytes. [Eight-wire regression](test_strip_mps.py)

## Central 20-wire Sycamore patch

The central 4 × 5 patch uses the same induced gates and column order as the [uniform-cap experiment](strip_mps.md). We scored every output against complex128 Cirq. Both methods finish with a readout cap of 32. All times include the adaptive pilot where applicable. Each value is one run.

| Moments | Uniform cap | Pilot-selected ranks | Uniform / adaptive time | Uniform / adaptive squared overlap | Uniform / adaptive expected XEB |
|---:|---:|---|---:|---:|---:|
| 41 | 32 | 16, 32, 32, 16 | 0.13 / 0.18 s | 0.01749 / 0.01749 | +0.027937 / +0.027937 |
| 41 | 128 | 16, 131, 125, 16 | 1.59 / 1.97 s | 0.04205 / 0.04225 | +0.054962 / +0.055706 |
| 81 | 32 | 16, 32, 32, 16 | 0.41 / 0.53 s | 0.00000122 / 0.00000122 | −0.000436 / −0.000436 |
| 81 | 128 | 16, 130, 126, 16 | 5.53 / 6.67 s | 0.0000652 / 0.0000709 | −0.000304 / −0.000636 |

The two central cuts competed for almost equal ranks. At 81 moments and cap 128, the small improvement in complex overlap accompanied a decrease in probability agreement as measured by XEB. The pilot at that setting increased peak RSS through evolution from 268 to 281 MiB. Methods ran in fresh processes with one BLAS thread. [Raw patch results](strip_budget_patch.json)

## Full 53-wire, 20-cycle circuit

All four reduced-kernel runs used the same 81 moments, readout cap of 32 and 2²¹ published outputs. The pilot used no published probabilities. Timings include circuit loading and evolution, plus pilot planning where applicable. RSS covers the whole worker through scoring. Rows are single runs on the same machine. [Uniform bond 32](strip_full_reduced32.json) · [Pilot at 32](strip_budget_full32.json) · [Uniform bond 64](strip_full_64_to_32.json) · [Pilot at 64](strip_budget_full64.json)

| Base cap, allocation | Load and evolve | Evolved tensors | Peak RSS | Slice mass / ideal | Conditional XEB | Shuffle SDs |
|---|---:|---:|---:|---:|---:|---:|
| 32, uniform | 19.55 s | 22.29 MiB | 502 MiB | 0.89% | -0.000924 | -0.82 |
| 32, pilot | 22.66 s | 22.26 MiB | 514 MiB | 2.59% | -0.001336 | -1.21 |
| 64, uniform | 168.49 s | 88.57 MiB | 728 MiB | 20.02% | +0.001092 | +0.75 |
| 64, pilot | 142.81 s | 88.50 MiB | 779 MiB | 6.00% | -0.000011 | -0.01 |

The last column expresses the exact conditional score in standard deviations under a hypothetical uniform shuffle of label assignments, holding both distributions fixed. For N outputs, writing r for their Pearson correlation, the ratio is r√(N−1). This follows from sampling the centered probabilities without replacement. It describes a label-shuffle baseline. The table uses all reference outputs in the slice and has no shot-sampling error. No row establishes the unrestricted million-shot XEB.

Adaptive allocation did recover correlations on the concentrated-cut control. On the original circuit it kept the tensor storage near the uniform budget and gave no consistent gain in fidelity. At base cap 64 the uneven ranks also shortened evolution despite the extra pilot, illustrating that tensor payload alone does not predict QR/SVD work. The timings are single observations.

## Reproduce

Use the [pinned source and amplitude archive](published_slice.md). From this directory:

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest test_strip_mps
# Repeat for moments 41 and 81, base cap 32 and 128. Omit --adaptive-bonds for the control.
python strip_readout.py SOURCE.py --cap 128 --kernel reduced --moments 81 --adaptive-bonds
# Run the original 53-wire circuit at base caps 32 and 64, scoring the published slice.
python strip_full.py SOURCE.py probs.tar.bz2 --evolution-cap 64 --adaptive-bonds --sampling-budget-seconds 0
```

The next experiment changed the timing of the compression while keeping the ranks fixed. [Two gates before one truncation](strip_gate_pairs.md)
