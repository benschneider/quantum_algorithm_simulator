# How much of the Sycamore state survives a layout change?

After the first eight moments of the original 53-qubit, 20-cycle seed-zero circuit, each column is still independent. All gates in the next window act within rows. This gives us a rare full-width checkpoint where we can verify exactly how much of the incoming state a compact row representation preserves, without ever forming a 53-qubit vector. The experiments below use the Python benchmark harness.

| Conversion at bond cap 32 | Incoming squared overlap retained, 53 qubits | Final XEB, all 24-qubit patch outputs | Final conditional XEB, published 53-qubit slice | 53-qubit load and evolution | Peak RSS through scoring |
|---|---:|---:|---:|---:|---:|
| Direct projection | 1.200% | +0.000631 | −0.000199 | 12.44 s | 505 MiB |
| Direct plus one refinement sweep | 1.621% | +0.000065 | −0.000592 | 12.31 s | 499 MiB |
| Sequential projection | 1.242% | −0.000102 | +0.003865 | 44.65 s | 3,102 MiB |

Timings are single observations with one BLAS thread and a 4 GiB worker limit. The sequential timing includes independent overlap verification. The 24-qubit patch has its own ideal distribution. The 53-qubit slice fixes 32 wires to zero and scores the remaining 2,097,152 outputs conditional on that event. The sequential method assigns the event only 48.3% of its ideal probability. All three methods agree with every ideal 12-qubit amplitude to within 3.1 × 10⁻¹⁶ when the cap permits exact evolution. All three score +0.000941 on the exhaustive 20-qubit patch. [Direct run](strip_factor_route.json) · [Refined run](strip_factor_refined_route.json) · [Sequential run](strip_sequential_route.json)

Exchanging adjacent wires retained 0.137% at the first change. Direct projection skips intermediate exchanges and builds each row boundary from the strongest correlations of the exact column factors. Refinement adjusts those choices against the same exact input. Sequential projection instead chooses each boundary after accounting for what survived at previous boundaries. At cap 128 direct projection retained 9.426% and one sweep raised it to 10.733%. Even the best possible choice across the hardest individual cut can retain at most 24.626% at that cap. These percentages describe the first change. At each of the four later changes the columns or rows were already coupled and the solver fell back to wire exchanges. [Cut bounds](layout_schmidt.json) · [Direct conversion](layout_factor_project.json) · [Refinement sweeps](layout_factor_refine.json)

The [second layout change](second_change.md) tests what happens once the incoming strips are entangled.

## Independent hardware-output check

We matched the two circuit files gate by gate over all 81 moments and evaluated the frozen models on all three million labels in the published Sunway archive. Each row identifies a hardware output and supplies its ideal probability. The table gives Pearson correlation between model and ideal probabilities across those rows. The archive's bit convention could not be independently verified, so both are reported.

| Frozen model | Left character is q0 | Left character is q52 |
|---|---:|---:|
| Earlier model used for one million draws | +0.000115 | −0.000276 |
| Sequential projection | +0.000820 | −0.000417 |

The correlations are close to zero. The published hardware rows themselves give linear XEB +0.001910 with an IID standard error of 0.000578. Zero of the earlier million model draws have an ideal probability supplied by the archive in either convention. Measuring unrestricted model XEB still requires ideal probabilities for the model's own draws or another validated estimator. [Gate and archive verification](hardware_reference.json) · [Model readout](hardware_label_readout.json) · [Pinned reference data](https://github.com/leao077/ma_TNC/tree/1d3c4153fc2317444f6be6cb070469bf3b754050/simulation_data)

## Reproduction

Use the [source and slice setup](published_slice.md), the dense 24-qubit reference for columns 2 through 7, and the pinned Sunway archive. The three trajectory drivers run the 12-, 20-, 24- and 53-qubit cases in separate workers.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python strip_factor_route.py SOURCE.py probs.tar.bz2 --ideal-24 ideal24.npy
python strip_factor_refined_route.py SOURCE.py probs.tar.bz2 --ideal-24 ideal24.npy
python strip_sequential_route.py SOURCE.py probs.tar.bz2 --ideal-24 ideal24.npy
python hardware_reference.py SOURCE.py n53_m20.qsim amps3M.zip shots.txt
python hardware_label_readout.py SOURCE.py amps3M.zip
```
