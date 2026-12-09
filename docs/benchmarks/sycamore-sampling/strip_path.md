# Applying complete Sycamore paths before compression

We compared three ways to evolve the same circuit on Apple silicon with one BLAS thread. The first processes the source moments with gates grouped by strip cut. The second processes individual gates in component order. The third uses exactly that component order and applies a complete crossing path before compressing. Components consist of disjoint sets of wires within each eight-moment window. Gates inside a single strip act directly on its physical bits. The approximate states can depend on the order of compression even though disjoint exact operators commute. [State update](strip_path.py) · [Operator validation](strip_window.md)

For each crossing path we pair the operator bond with the incoming state bond. A left-to-right QR sweep restores the canonical form before right-to-left projections retain the chosen bond dimension. In a small entangled control with a cap of two, the result matched an independently evolved dense state compressed by explicit SVD. An untruncated 12-wire, 81-moment patch matched Cirq on all 4,096 amplitudes with maximum error 3.78 × 10⁻¹⁶. [Tests](test_strip_path.py)

## Why an individually small operator can still be difficult to apply

Consider a fixed cut between columns. In the window spanning moments 9–16, eight disconnected paths cross the cut after column 4. Each crosses once. Gates on either side of a crossing are local unitaries for this bipartition and preserve the crossing gate's operator Schmidt coefficients. Across independent components those coefficients tensor-multiply. We can therefore compute the complete spectrum of the window across this cut using just eight four-by-four decompositions and a product of their spectra.

Every crossing has rank four. Their product has rank **65,536**. The leading 32 terms account for **0.08357%** of its normalized squared Frobenius norm. Retaining 99% takes **64,523 terms**. This is an operator statement for arbitrary inputs across that cut. The 38.6 KiB factored window can still be stored exactly, and a particular input state or a contraction along another cut can have a much smaller rank. The spectrum calculation explicitly declines a cut if two of its crossings belong to the same connected component. A dense five-wire test checks the product rule including local unitaries and reversed gate orientation. [All 99 window/cut spectra](path_cut_spectrum.json) · [Calculation](path_cut_spectrum.py) · [Dense test](test_path_cut_spectrum.py)

## Patch scores

The table compares the two methods with matched component order. Each pair of values is **gate-by-gate / whole path**. The reference is the full independently simulated complex128 Cirq distribution, with 1,048,576 or 16,777,216 output probabilities. Both methods keep the stated bond through scoring. Time covers evolution including path compilation. Peak process RSS is recorded before reference scoring. Times are individual measurements with some independent workers running concurrently. The raw reports include the gate-by-cut baseline and peak RSS through scoring. [Bond 32](strip_path_patch.json) · [Bond 128](strip_path_patch128.json)

| Wires | Bond | Evolution (s) | Peak RSS (MiB) | Squared overlap | Full-distribution linear XEB |
|---:|---:|---:|---:|---:|---:|
| 20 | 32 | 0.55 / 1.63 | 226 / 253 | 1.38e-06 / 1.86e-06 | +0.000252 / -0.001090 |
| 24 | 32 | 0.78 / 2.64 | 225 / 249 | 2.96e-07 / 2e-08 | +0.000701 / -0.000055 |
| 20 | 128 | 7.07 / 13.99 | 282 / 685 | 0.000391 / 0.000384 | +0.001070 / -0.001124 |
| 24 | 128 | 12.65 / 32.42 | 322 / 880 | 4.14e-07 / 8.65e-08 | +0.000044 / -0.000341 |

## Original 53 wires and 20 cycles

All three fresh workers evolved the original 3,263 gates across 81 moments with retained bond 32. Each scored all 2,097,152 outputs in the published slice, where 32 specified bits are fixed to zero. Slice mass is the model's probability of that event divided by its ideal probability. Conditional linear XEB scores the distribution *within* that event. The two metrics can move independently. Load and evolve includes path compilation. RSS is the peak of the worker including scoring. [Full measurements and input digests](strip_path_full.json)

| Evolution | Load and evolve | Peak RSS | Slice mass / ideal | Conditional linear XEB |
|---|---:|---:|---:|---:|
| Gates by strip cut | 21.97 s | 490 MiB | 15.71% | +0.000207 |
| Gates in path order | 24.93 s | 484 MiB | 211.21% | +0.000476 |
| Whole paths | 208.86 s | 1,594 MiB | 1.26% | −0.002157 |

Compiling the paths took 0.18 s. Applying them with the expanded intermediate bonds and restoring the canonical state dominated the whole-path run. Gate-by-gate evolution scored higher on both patch widths at both caps in matched order. The full-circuit conditional score also fell. These measurements favor retaining the gate-by-gate update for this circuit. Full-distribution XEB on the original circuit remains unknown. This experiment generated no new unrestricted shots.

## Reproduce

Use the [pinned source, archive and environment](published_slice.md). From this directory run the commands below. The patch runner can generate its own dense reference. Supplying the cached 24-wire reference additionally checks its pinned digest. All scoring targets are accessed after the candidate state has been evolved.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest test_path_cut_spectrum test_strip_path test_strip_window_operator
python path_cut_spectrum.py SOURCE.py
python strip_path_patch.py SOURCE.py --cap 32
python strip_path_patch.py SOURCE.py --cap 128 --columns 5 6
python strip_path_full.py SOURCE.py probs.tar.bz2
```

The next experiment changed the cut between windows and measured the loss from reordering the state itself. [Moving cuts and unrestricted draws](strip_moving.md)
