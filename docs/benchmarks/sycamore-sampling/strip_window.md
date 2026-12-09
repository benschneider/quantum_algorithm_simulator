# Refining short windows of Sycamore gates

We started each window from its incoming approximate state, evolved the next gates at a wider bond, then reduced the bond before continuing. The optional refinement holds that wider target fixed. It projects one MPS site at a time in canonical form, visiting the chain in both directions. Each local update maximizes the overlap with that window target for the current surrounding tensors. Neither the target nor the refinement uses the ideal output. This is an application of established variational MPS compression. [Kernel](strip_window.py) · [Schollwöck, section 4.5.2](https://arxiv.org/abs/1008.3477)

## Full 53-wire, 20-cycle circuit

Every run used all 81 moments and finished at readout bond 32. The windowed runs could grow to 48 for eight moments, then returned to 32. Scores cover all 2,097,152 published outputs with 32 designated wires fixed to zero. Conditional XEB measures agreement after renormalizing the distributions inside that slice. The mass ratio measures how likely the slice was before renormalizing. Load and evolve includes intermediate compression and sweeps. Times are single measurements on a local ARM CPU with one BLAS thread per worker. The direct-32 baseline was reused from the matched by-cut run. [Raw reports and provenance](strip_window_full.json)

| Method | Load and evolve | Peak worker RSS | Slice mass / reference | Conditional XEB |
|---|---:|---:|---:|---:|
| Direct bond 32 | 18.89 s | 496 MiB | 15.71% | +0.000207 |
| Direct bond 48, round at end | 61.78 s | 627 MiB | 151.12% | +0.001115 |
| Eight moments, round only | 51.96 s | 584 MiB | 115.43% | +0.000412 |
| Eight moments, round and refine | 66.98 s | 573 MiB | 5.45% | +0.001389 |

Refinement improved every nontrivial window fit in its own trajectory. The final conditional XEB increased, and the slice mass fell to about one eighteenth of the ideal value. The original unrestricted million-shot XEB remains unmeasured. This comparison generated no new full-circuit shots.

## Whole-distribution controls

The 20- and 24-wire patches used evolution bond 192 within an eight-moment window, bond 128 between windows and bond 32 for final scoring. The direct methods used their specified bond until final scoring. Each patch includes all 81 induced moments. XEB below is the exact distribution mean using every output of a separate complex128 Cirq simulation. [Patch reports](strip_window_patch.json) · [Exact-window diagnostic](strip_window_exact.json)

| Method | 20-wire squared overlap | 20-wire XEB | 24-wire squared overlap | 24-wire XEB |
|---|---:|---:|---:|---:|
| Direct 128 | 0.0000990 | −0.000302 | 1.38 × 10⁻⁸ | −0.000007 |
| Round each window | 0.000898 | +0.001192 | 1.28 × 10⁻⁸ | −0.000668 |
| Round and refine each window | 0.000888 | +0.002563 | 4.24 × 10⁻⁸ | +0.000385 |
| Direct 192 | 0.002550 | +0.003558 | 2.26 × 10⁻⁷ | −0.000224 |
| Exact dense window, then round | 0.003602 | +0.004053 | 2.53 × 10⁻⁶ | +0.000256 |

For the last row we evolved only the incoming approximate state and the next eight moments exactly with Cirq, then compressed to 128 without a variational sweep. This isolates the effect of truncation inside the wider target. At 24 wires it increased final squared overlap by 197× relative to round-only MPS windows. Evolution took 128.71 s versus 18.41 s, and the exact-window process peaked at 1.90 GiB including reference scoring. At the same width this higher-overlap state scored lower in XEB than the refined MPS windows. The two metrics assess different properties.

Windows of 8 and 16 clock moments gave the same refined results to numerical precision on these patches. The extra boundaries fell where no inter-column gate enlarged the retained bonds. Counting four **crossing moments** per window created boundaries after moments 23 and 55. Final squared overlaps were 0.001266 and 1.61 × 10⁻⁷ at 20 and 24 wires. Refining only the final direct-192 readout increased the 24-wire overlap from 2.26 × 10⁻⁷ to 3.09 × 10⁻⁷. Full window diagnostics, times and RSS are in the patch reports.

## Exact operators for the original windows

We built the wire-interaction graph independently for each eight-moment window. Every complete window of the 53-wire circuit divides into ten path components of at most nine wires. Each edge receives exactly one two-wire gate in that window. A gate on two qubits has operator Schmidt rank at most four. Because there is only one such gate crossing each path cut, the entire component unitary admits an exact matrix-product operator of bond at most four. Gates within either side of a cut do not increase that bound. The final moment consists only of single-wire operations.

The compiler applies the source gates to halves of normalized Bell pairs in path order and reshapes the resulting tensors into operators on the physical wires. It checks the path and edge-use conditions before accepting a component. All component tensors of one complete 53-wire window occupied **39,488 bytes** in complex128. We reconstructed the component matrices and compared **6,040,092 complex entries** across all 11 windows with independently generated Cirq matrices. Maximum absolute error was 1.35 × 10⁻¹⁵. This storage figure covers operator tensor arrays. Successive windows can act along different paths, and the incoming state can be entangled across them. Applying and composing those operators while retaining accurate correlations remains open at full width. [Compiler and validation](strip_window_operator.py) · [Measurements](strip_window_operator.json)

## Reproduce

Use the [pinned source and amplitude archive](published_slice.md). The exact dense windows are a small-patch diagnostic. The full 53-wire runner checks its separate worker against 4 GiB. All reported data are from research harnesses.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest test_strip_window test_strip_window_exact test_strip_window_operator
python strip_window_patch.py SOURCE.py --columns 5 --window 8 --sweeps 1
python strip_window_full.py SOURCE.py probs.tar.bz2
python strip_window_operator.py SOURCE.py
```

For the patch ablations, use `--window 0 --sweeps 0 --cap 128` or `--cap 192` for direct evolution, `--sweeps 0` for window rounding, `--window 4 --count-crossings` for the event-based schedule, and `--readout-sweeps 1` to refine only the readout of a direct run.

We subsequently applied the complete crossing paths to entangled strip states and measured the combined operator spectrum where several paths cross one column boundary. [Whole-path updates and cut spectra](strip_path.md)
