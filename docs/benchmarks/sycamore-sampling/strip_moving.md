# Moving the cut on the original Sycamore circuit

In each eight-moment window we counted the two-wire gates that cross a strip boundary for row strips and for column strips. We used the orientation with fewer crossings and kept the current orientation on ties. The rule reads only the source circuit. It made every gate local in the 53-wire, 20-cycle benchmark, and gave the same orientation sequence on the induced 20- and 24-wire patches. To change orientations, we split the strips into individual wires with exact QR, exchange neighbors while updating logical wire labels, and join the new strips. The cap applies both to exchanges and to exposed strip boundaries unless an exchange cap is specified separately. [Implementation](strip_moving.py) · [Correctness controls](test_strip_moving.py)

## Original circuit

Each single-threaded local worker evolved all 3,263 original gates and enumerated the same published set of 2,097,152 outputs with 32 specified bits fixed to zero. The fixed-column baseline is the prior matched run. Peak RSS includes slice scoring. The returned-column run adds a final lossy layout conversion for comparison. The sampler can use the final rows directly. [Runs, source hashes and settings](strip_moving_full.json)

| Layout, retained bond 32 | Load and evolve | Peak RSS | Slice probability / ideal | Conditional XEB |
|---|---:|---:|---:|---:|
| Fixed columns | 21.97 s | 490 MiB | 15.7% | +0.000207 |
| Moving, finish in rows | 12.94 s | 501 MiB | 24.3% | −0.001617 |
| Moving, return to columns | 18.06 s | 521 MiB | 117.0% | +0.006744 |

The final conversion adds 680 representation exchanges, 628 of which discarded measurable squared weight. It uses no new physical gates. The effective number of outcomes within the slice, computed as the reciprocal of the sum of squared conditional probabilities, falls from 365,045 to 90,446. The returned-column score lies 2.07 standard deviations above zero under random reassignment of the reference probabilities to the slice labels. This diagnostic accounts for concentration within the slice. Extrapolation to unrestricted outputs would require independent evidence.

## Everywhere we know the answer

On 12 wires the moving layout at cap 64 agreed with all 4,096 Cirq amplitudes within 1.16 × 10⁻¹⁵, including 108 wire exchanges. At cap 32, fixed columns remained exact and moving cuts retained 28.9% squared overlap. Three four-wire columns have possible strip ranks of at most 16. Four three-wire rows admit a central rank up to 64. The orientation with fewer crossing gates can require a larger state rank.

The following comparisons score all 16,777,216 outputs of the 24-wire patch against a separately generated complex128 Cirq reference. Timings are individual evolution measurements. Some independent workers ran concurrently. Peak RSS is measured before loading the reference. [Bond 32](strip_moving_patch.json) · [Bond 128](strip_moving_patch128.json) · [Final rows](strip_moving_patch_native.json) · [Untruncated control](strip_moving_patch64.json)

| Method | Bond | Evolution | Peak RSS | Squared overlap | Full XEB |
|---|---:|---:|---:|---:|---:|
| Fixed columns | 32 | 0.67 s | 226 MiB | 1.77 × 10⁻⁷ | −0.000119 |
| Moving, finish in rows | 32 | 1.14 s | 235 MiB | 4.13 × 10⁻⁸ | −0.000679 |
| Moving, return to columns | 32 | 1.45 s | 236 MiB | 3.47 × 10⁻⁸ | −0.000078 |
| Fixed columns | 128 | 11.14 s | 323 MiB | 4.85 × 10⁻⁷ | −0.000441 |
| Moving, finish in rows | 128 | 16.60 s | 388 MiB | 1.36 × 10⁻⁷ | +0.000063 |
| Moving, return to columns | 128 | 20.30 s | 383 MiB | 1.84 × 10⁻⁷ | +0.000256 |

We isolated the cost of the representation change by directly transposing the *incoming candidate* dense vector on small patches, then compressing once into the new strips with sequential SVD projections. At 24 wires and cap 32, converting after moment 56 retained only 0.94% squared overlap with its incoming candidate. This loss arose even without intermediate exchange truncations. Final native-row XEB was +0.000278 and converting back to columns gave +0.000057. Widening only the exchange cap to 128 in the wire-exchange algorithm, while retaining 32 at strip boundaries, produced final XEB −0.000119. [Direct projection](strip_moving_direct.json) · [Wider exchanges](strip_moving_exchange128.json)

A second experiment joined adjacent columns to absorb some crossing gates. On 24 wires it hid 60 of 100 crossings and scored +0.000922 after final conversion, while squared overlap fell to 3.60 × 10⁻⁸. A fixed pairing selected from all source gates reproduced the windowed result within 6 × 10⁻¹⁴ on both patches. At full width pairing all adjacent columns exceeds 4 GiB at saturated bond 32 for stored tensors plus one maximum-sized output. A subset of pairs hides 17 of 43 crossings in a horizontal window for a 1.26 GiB partial array estimate. Workspace and process overhead would need measuring before adopting that layout. [Patch runs](strip_dimer_patch.json) · [Full-width cost estimates](moving_cut_cost.json)

For a direct check of how much state survives the first 53-wire layout change, see the [factor conversion experiments](factor_conversion.md).

## Unrestricted draws

A separate process accepted only the source circuit and an output path. It used the returned-column candidate, fixed PCG64 seed 20261209 and independent draws from its Born conditionals. It wrote and re-read 1,000,000 full 53-bit outcomes, 54,000,000 bytes in q0-first text order. It took 70.71 s including startup and verification, with 402.4 MiB peak process RSS. The maximum difference between an observed one-wire frequency and its independently contracted generating-state probability was 0.001144 across all 53 wires. The largest standardized difference was 2.29 binomial standard errors. None of the shots matched the published slice. The ideal unrestricted linear XEB remains unmeasured. [Sampling run](strip_moving_shots.json) · [All 53 marginals](strip_moving_shot_validation.json)

A second fresh worker reproduced the complete file digest, 646d82d5b5e7b558f6b35434da257e2e9cb9ed0f4088f47d7ec1991a5847763a. [Replay report](strip_moving_shots_replay.json)

## Reproduce

Use the [source and reference setup](published_slice.md) from this directory. The shooting command requires a new output file. The numerical experiments use one BLAS thread per worker and the full scoring and sampling harnesses monitor worker RSS against 4 GiB.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python strip_moving_patch.py SOURCE.py --cap 32 --methods fixed moving moving-native
python strip_moving_patch.py SOURCE.py --columns 5 6 --cap 128
python strip_moving_full.py SOURCE.py probs.tar.bz2
python strip_moving_shots.py SOURCE.py shots.txt
python strip_moving_validate_shots.py SOURCE.py shots.txt
```
