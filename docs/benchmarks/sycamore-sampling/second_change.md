# When changing the strip layout loses phase information

At moment 24 of the 53-qubit Sycamore circuit, the row strips are already entangled. The next 16 moments act within columns, after which the gates again act within rows. We tested two decisions separately. First, how faithfully can we rewrite the same incoming state in columns? Second, is it worth rewriting it at all for those 16 moments?

## One conversion, same incoming state

The alternative builds the new column strips one row at a time, carrying the open MPS bond into the next row. Successive rows are traversed in opposite directions to keep that bond at the edge. Large local matrices use a tiled randomized projection with a fixed seed. Each comparison starts from byte-identical incoming tensors. The 20- and 24-qubit comparisons contract every output amplitude.

| Qubits | Squared overlap after exchanges | Squared overlap after row-by-row conversion | Final XEB after exchanges | Final XEB after row-by-row conversion |
|---:|---:|---:|---:|---:|
| 12, exact control | 100% | 100% | +1.003651 | +1.003651 |
| 20 | 1.830% | 2.013% | +0.000941 | +0.001997 |
| 24 | 0.543% | 0.677% | +0.000065 | +0.000450 |
| 53 | ≤0.000245%* | ≤0.00161%* | −0.000592† | −0.001604† |

\* Approximate 95% upper endpoints from independent draws, 65,536 from each state per method. Both intervals include zero. The reported overlap is relative to the incoming approximate state at this switch. † Conditional XEB over the 2,097,152 outputs of the published fixed-bit slice. The smaller patches use exhaustive XEB.

At 53 qubits, row-by-row conversion took 10.12 s versus 2.39 s for wire exchanges. Load and full evolution took 20.18 s versus 12.42 s. Peak RSS through scoring was 1,388 versus 492 MiB. The overlap of amplitude magnitudes rose from 0.0854 to 0.3643 (standard errors 0.0005 and 0.0009). The complex contributions still cancelled. A method can put weight on more of the right bitstrings and still lose the relative phases that later gates use. [Matched runs, sampling uncertainties and exact controls](strip_second_change.json)

## Holding one layout for the whole excursion

We also kept rows through moments 25–40 and applied the gates across the row boundaries. For the small patches, Cirq evolved the same incoming MPS exactly through those 16 moments. The reported percentage is squared overlap with that exact continuation after returning to bond cap 32. The 12-qubit control was exact to floating-point precision with cap 64.

| Patch | Switch to columns and back | Stay in rows, cap 32 | Stay in rows, temporarily allow 64 | Stay in rows, temporarily allow 128 |
|---|---:|---:|---:|---:|
| 20 qubits | 0.02304% | 0.06553% | 0.19081% | 0.64524% |
| 24 qubits | 0.001685% | 0.003691% | 0.011176% | 0.020360% |

These runs compare the same input and apply the same gates. Temporary capacity delays the point at which correlations must be discarded. The score after compression measures how much of the benefit stays in the smaller representation. [Local controls and full-depth runs](strip_hold_layout.json)

Wider temporary bonds improved the exact local score on both patches, including after recompression. At full depth the 20-qubit exhaustive XEB went from +0.002256 at fixed cap 32 to −0.002206 at temporary cap 64, and the 24-qubit score went from +0.000369 to −0.000015. At 53 qubits the conditional slice scores were −0.000756 and −0.000895, respectively. Temporarily allowing 64 raised 53-qubit load and evolution from 15.1 s to 70.9 s and peak RSS through scoring from 507 to 720 MiB. Improving a single window did not reliably improve the complete circuit.

## What the bond limit alone can explain

Across any one target cut, the top 32 eigenvalues of the incoming state's reduced density matrix sum to the largest squared overlap attainable by a state of rank 32 across that cut. Taking the smallest such sum over the destination cuts gives an upper bound on a complete bond-32 representation. We computed all spectra on the patches. The bounds were **21.85% at 20 qubits** and **6.45% at 24 qubits**. The best tested second-change conversions reached 2.01% and 0.68%, respectively. Multiple cuts must be satisfied simultaneously, so these ceilings alone cannot say how much of the gap an algorithm can recover. [Exact per-cut spectra](strip_second_bounds.json)

At 53 qubits we used a pair of independent Born samples and a partial swap to estimate purity across the preselected central 24|29 cut. Cauchy–Schwarz gives a rank-32 mass ceiling of √(32 × purity). With 131,072 sampled pairs the one-sided 95% ceiling was 34.1%. Its width is too large to explain the near-zero overlap of the two conversions. [Replica-swap estimates and controls](strip_swap_purity.json)

A lower-variance estimate comes from measuring only one side of the cut in two independent draws. The two conditional states on the other side are still MPSs, so their overlap can be contracted exactly. The mean of their **squared, normalized overlaps** is the purity. Across the same 24|29 cut it was (2.31 ± 0.29) × 10⁻⁶ (one Monte Carlo standard error, 65,536 pairs). A one-sided bounded-variable confidence calculation gives a **4.21% upper ceiling at 95% confidence** on the squared overlap attainable across this cut at rank 32. That bound applies to any such conversion of this incoming state. Multiple cuts and the rest of the circuit can cause further loss. This run took 66.1 s and 396 MiB peak RSS. The 12- and 20-qubit estimates agreed with the exact purities within one standard error. [Conditional estimator and controls](strip_conditional_purity.json)

The Rust core exposes the same observable on a `PairedSiteState`. A caller can choose noncontiguous logical wires. For example, this estimates whether a proposed cut across wires 0, 3 and 7 is compatible with a rank-32 representation:

```rust
let estimate = state.estimate_subsystem_purity(&[0, 3, 7], 65_536, 42)?;
let max_squared_overlap = (32.0 * estimate.upper_purity_95()).sqrt().min(1.0);
```

The limit is one-sided and applies to the preselected cut. The 53-qubit timings above are for the Python strip benchmark. [Rust API and tests](../../../crates/quantsim_core/src/core/paired_site/purity.rs)

## When replay is cheaper and exact

We also tested three 40-qubit grids with local non-Clifford phases, horizontal CZ gates, one to five vertical CZ bridges per row boundary, and a final H. Starting in a product state, each crossing CZ can at most double the Schmidt rank. Across every cut in the destination layout, at most five CZ gates cross during the entire preparation, so bond 32 suffices at every step. The benchmark checks this before replay. The more general certificate counts nonzero two-by-two operator blocks and also enforces physical cut dimensions and neighboring-site support. A refusal leaves exactness undetermined.

| Vertical bridges per boundary | Exchange retained | Row-by-row retained | Direct replay in destination layout |
|---:|---:|---:|---:|
| 1 | 100% | 100% | Exact in 0.093 s |
| 3 | 22.99% | 19.70% | Exact in 0.091 s |
| 5 | 2.41% | 0.22% | Exact in 0.095 s |

Both endpoint layouts fit the bond cap. Intermediate layouts during conversion can require a larger bond. Each squared overlap was contracted against the certified state across the entire register. We also checked 1,024 complex amplitudes of the replay against a closed-form reference on each grid. Maximum absolute errors scaled by 2²⁰ were below 3 × 10⁻¹⁴. [Grid controls](strip_grid_conversion.json)

The same certificate declines the original 53-qubit Sycamore prefix at bond 32. Replaying the first 24 moments anyway improved the true prefix squared overlap on the 20-qubit patch from 0.570% to 1.766%, and on the 24-qubit patch from 0.114% to 0.602%. Full-depth XEB fell on both patches and the 53-qubit fixed slice. When replay is certified it offers a path to exact recovery. These results give no general reason to favor uncertified replay. [Prefix and full-depth runs](strip_prefix_replay.json)

## Reproduce

Use the [reference setup](published_slice.md), the same seed-zero source and the dense 24-qubit patch for columns 2 through 7. Each trajectory runs in a separate worker under a 4 GiB RSS guard.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python strip_second_change.py SOURCE.py probs.tar.bz2 --ideal-24 ideal24.npy --bridge-shots 65536
python strip_hold_layout.py SOURCE.py probs.tar.bz2 --ideal-24 ideal24.npy
python strip_second_bounds.py SOURCE.py
python strip_swap_purity.py SOURCE.py
python strip_conditional_purity.py SOURCE.py
python strip_grid_conversion.py
python strip_prefix_replay.py SOURCE.py probs.tar.bz2 --ideal-24 ideal24.npy
```
