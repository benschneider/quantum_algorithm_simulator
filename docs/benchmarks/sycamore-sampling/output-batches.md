# Nearby output amplitudes in one contraction

In the 53-wire seed-0 circuit at editor step 29, leaving six neighboring outputs open returned all 64 assignments to q0–q5 in one tensor. Each of the other 47 bits was fixed by the basis word `0x12adfb4480db3`. This computes complex amplitudes. Probabilities for those six wires alone would require summing over the other wires.

| Variable wires | Amplitudes | Separate contractions | One batch, original root | One batch, reselected root | Peak RSS in the same order (MiB) |
|---|---:|---:|---:|---:|---:|
| q0, q1 | 4 | 46.4 ms | 14.7 ms | 13.7 ms | 82 / 78 / 86 |
| q0, q52 | 4 | 58.0 ms | 22.2 ms | 31.9 ms | 90 / 113 / 114 |
| q0–q5 | 64 | 818.0 ms | 14.0 ms | 18.4 ms | 97 / 81 / 78 |

When the variable wires meet in a small branch of the contraction tree, the expensive part of the circuit is identical across outputs. For q0–q5, the original root required 175.38 million complex multiplications for the entire batch and 175.24 million for one fixed word. For the geographically separated q0 and q52, the batch required 339.55 million. Reselecting the root had little effect on arithmetic here, and its wall-time benefit varied. These timings support reusing the existing root when moving it offers negligible modeled savings.

Times are medians of three numerical evaluations. All three methods reused the same scalar plan. Separate contractions rebuilt the fixed-output vectors for each word during setup and reused the contraction order across words, with no cross-word numerical cache. The batch uses a free output axis for each variable wire. For reselected roots, two passes over the tree score possible roots by multiplication count plus 64 times the count of entries written. The lowest-cost admissible candidate is checked for modeled peak tensor storage. Planning and building inputs are recorded separately. Each row and method used a fresh single-threaded Python worker with a 48 MiB modeled tensor cap and a 650 MiB RSS guard. A separate step-49 computation was active on this machine. [Timings, plans and reference values](output_batch_control.json)

Every batched entry was compared with its separately contracted fixed word. The largest absolute difference was 2.36 × 10⁻²³ and the largest relative difference was 5.48 × 10⁻¹⁵. An independent five-wire dense Cirq test checks all output words, variable-axis ordering, spectator wires and trailing fSim and Rz gates. A second test compares a sliced network with unequal internal dimensions against a direct Einstein sum. [Correctness tests](test_output_root.py)

At step 49 a lower bound on memory speeds up rejected plans. A contraction must hold both inputs and its result at once. Summing their sizes at each merge, then taking the largest such sum in the subtree, rejects impossible roots before building their contraction paths. On the saved step-49 tree the q0/q52 search fell from 3.811 s to 4.93 ms median over three planning trials at a 1,050 MiB modeled limit. Both searches declined the batch. For q0–q5 both accepted a plan with 1,024 MiB modeled live storage, in 11.16 ms either way (rounded). These are planning times.

To reproduce one row, run the following in this directory with the benchmark dependencies. Use `--wires 0 52` or `--wires 0 1 2 3 4 5` for the other rows.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for mode in separate same-root rooted; do
    python output_batch_control.py "$mode" --step 29 --wires 0 1
done
python -m unittest test_output_root
```

## Complete step-45 batch

At step 45 the 53-wire circuit returned all four amplitudes for q0 and q1 with the remaining wires fixed to zero. Each calculation summed all 64 slices of the saved tree in complex128. The editor batch reused the tree with the root chosen for those two open wires. A separate worker for each reference word constructed fixed gate tensors directly from the hash-checked published Cirq source.

| Calculation | Amplitudes | Numerical time | Peak combined RSS |
|---|---:|---:|---:|
| Two open outputs, editor circuit | 4 | 49.61 s | 1.51 GiB |
| Four fixed words, published Cirq gates | 4 | 192.89 s total | 1.43 GiB maximum |

All four amplitudes agreed within 9.76 × 10⁻¹⁴ relative error. The zero component also matched the previously archived Cirq calculation using a different contraction order within 5.54 × 10⁻¹⁴. The numerical runs shared cotengra and NumPy and used one BLAS thread. The batch took 50.59 s including setup and the independent scalar calculations ran successively. The controller sampled its combined RSS with the worker every 50 ms against a 4 GiB limit. [Four complex amplitudes and validation](output_batch_step45.json)

```sh
python output_batch_slices.py --wires 0 1
for word in 0 2 1 3; do
    python output_batch_slices.py --source /path/to/circuit_n53_m20_s0_e0_pABCDCDAB.py --word "$word"
done
```
