# When to compress gates crossing the same cut

A single gate can temporarily raise the entanglement across a cut, even when the next gate removes it. An MPS that truncates after the first gate cannot restore discarded components by applying the second gate. We tested how much that matters on the original calibrated Sycamore circuit.

The grouped-column research kernel exposes the active bits of each site while factoring the other bits out with QR. It applies up to two disjoint gates between the same two sites and performs a single SVD to restore the chosen rank. Each gate acts on its original ordered pair of wires. Two gates expose four bits in total, so each decomposition can cost more work even though fewer are needed. The cap applies to the retained bonds, and temporary workspace is measured separately through peak RSS. [Implementation](strip_mps.py)

We compared three schedules. **Source** applies the source ordering and truncates after each gate. **By cut** brings gates on the same cut together within a Cirq moment and still truncates after each gate. **Paired** uses that same ordering and truncates after each pair or remaining singleton. All reordering is restricted to operations on disjoint physical wires within a single moment. Comparing by cut with paired isolates the timing of compression. Source is included because reordering alone can change a truncated trajectory.

## A circuit where the difference is exact

Prepare a Bell pair in each of two sites, then swap both wires of the first site with their counterparts in the second. Halfway through the exchange four equal Schmidt components cross the cut. After both swaps the cut has rank one again. With a retained bond cap of one, both gate-by-gate schedules gave 0.25 squared overlap with the ideal final state. The paired update reproduced every amplitude within 1e-12. A separate test covers reversed wire order, asymmetric complex gates, changes of cut and an unpaired final gate. [Tests](test_strip_mps.py)

## All complete 4 × 5 patches

Each cell lists **by cut / paired**. Both runs finish with a bond cap of 32. The three additional origins cover every other complete 4 × 5 rectangle on this chip. They overlap geographically and share gates, so these are related controls on one seed. Source-order measurements for the central patch are included in the raw data.

| Top-left row, column | Moments | Evolution cap | Final squared overlap | Final expected XEB | Evolution time |
|---|---:|---:|---:|---:|---:|
| 3, 3 | 41 | 32 | 0.0176605 / 0.0250538 | +0.029487 / +0.039034 | 0.12 / 0.26 s |
| 3, 3 | 41 | 128 | 0.0417597 / 0.0496056 | +0.054407 / +0.061710 | 1.35 / 1.16 s |
| 3, 3 | 81 | 32 | 1.74464e-07 / 3.77739e-06 | +0.000766 / -0.001112 | 0.38 / 0.86 s |
| 3, 3 | 81 | 128 | 9.89825e-05 / 0.000552606 | -0.000302 / +0.001535 | 4.68 / 3.98 s |
| 3, 3 | 81 | 192 | 0.00255039 / 0.00746086 | +0.003558 / +0.008645 | 8.71 / 9.09 s |
| 2, 4 | 81 | 128 | 9.36716e-05 / 0.000616975 | +0.000199 / -0.000297 | 5.80 / 4.63 s |
| 3, 2 | 81 | 128 | 0.0001741 / 0.000731583 | +0.000309 / +0.000756 | 5.46 / 4.84 s |
| 4, 2 | 81 | 128 | 6.59632e-05 / 0.000549758 | +0.000124 / +0.000420 | 5.03 / 4.55 s |

On the central patch at bond 192, the squared overlap before final compression increased from 0.0286 to 0.0911. At bond 256, where the uncompressed evolution can be exact, the paired kernel's maximum complex amplitude error against Cirq was 8.68e-17. [Raw results](strip_gate_pairs_patch.json)

## Original 53-wire, 20-cycle circuit

Each run evolved all 2,833 one-wire and 430 two-wire gates. A separate scorer computed conditional XEB on all 2²¹ published outputs obtained by fixing 32 wires to zero. The slice mass column measures the total probability assigned to this subset relative to the reference. The table uses the prior reduced-kernel baseline for the cap-64 source row. [Raw full-width results](strip_gate_pairs_full.json) · [Reference scope and convention](published_slice.md)

| Evolution cap | Schedule | Cross-cut SVDs | Load and evolve | Peak worker RSS through scoring and controls | Slice mass / ideal | Conditional XEB |
|---:|---|---:|---:|---:|---:|---:|
| 32 | source | 215 | 19.95 s | 509 MiB | 0.89% | -0.000924 |
| 32 | by-cut | 215 | 18.89 s | 496 MiB | 15.71% | +0.000207 |
| 32 | paired | 130 | 23.39 s | 483 MiB | 0.53% | +0.000243 |
| 64 | source | 215 | 168.49 s | 728 MiB | 20.02% | +0.001092 |
| 64 | by-cut | 215 | 176.79 s | 705 MiB | 4.56% | -0.003290 |
| 64 | paired | 130 | 168.51 s | 855 MiB | 35.57% | -0.000734 |

Pairing eliminated 85 of 215 decompositions. At bond 64 it brought the conditional score closer to zero than the by-cut control. At both tested ranks the paired scores remained close to zero. The three schedules produce materially different distributions after truncation. The evidence supports paired updates as a candidate on smaller grids with adequate rank. It does not establish the target fidelity for unrestricted samples from this 53-wire circuit. These comparisons scored distributions directly and did not draw a new million-shot stream. The experiment uses the Python research kernel.

## Reproduce

Use the original circuit and archive from the [published-slice instructions](published_slice.md). Times are single observations on the local ARM machine with one BLAS thread per worker. Some independent comparisons ran concurrently. The full-circuit guard applies to each worker's RSS. The reference distribution enters only during scoring. All restricted-patch metrics compare with dense complex128 Cirq using all 1,048,576 outputs after dropping gates that touch wires outside the patch.

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m unittest test_strip_mps test_sparse_couplers test_mps_routing xeb_test
python strip_readout.py SOURCE.py --origin 3 3 --cap 128 --kernel reduced --moments 81 --schedule paired
python strip_full.py SOURCE.py probs.tar.bz2 --evolution-cap 32 --schedule paired --sampling-budget-seconds 0
```

Repeat with schedules `source` and `by-cut` for comparison. For the full circuit, base cap 64 is followed by the same readout cap of 32. All raw runs and reference scope are recorded below.

The nested-width sweep holds depth and bond caps fixed while adding columns and scores every output against Cirq. [Where the central cut becomes limiting](strip_width.md)
