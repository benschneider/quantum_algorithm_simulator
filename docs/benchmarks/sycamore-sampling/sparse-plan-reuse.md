# Reusing a contraction plan across output groups

A batch can contain several groups with the same projected tensor axes. The candidate reuses the preceding group’s contraction order after checking those axes and the available memory and work. Each group still contracts its own tensor values.

## Matched measurements

One native worker on an Apple M1 Max, release build, 2026-12-09. Each measurement started a fresh process. Each version ran twice per row, with two extra pairs on the two rows with the widest spread. Version order was counterbalanced. Runtime includes planning, contraction and output assembly. Peak RSS is the largest of the whole-process high-water marks measured by macOS `wait4`. The 53-wire rows use the public amplitude API. The ring exercises the sliced route directly because the public dispatcher chooses Compact.

| Circuit / editor step | Output addresses | Before, s (each run) | Reuse, s (each run) | Peak RSS, before / reuse (MiB) | Plan hits / groups |
|---|---|---:|---:|---:|---:|
| Sycamore 33 | q0 clusters | 2.243 / 2.227 | 2.073 / 2.120 | 111.1 / 111.0 | 1/2 |
| Sycamore 33 | q52 clusters | 3.755 / 1.690 / 1.652 / 1.650 | 1.981 / 1.527 / 1.497 / 1.500 | 95.1 / 93.9 | 1/2 |
| Sycamore 33 | 4 scattered | 4.651 / 4.129 | 3.729 / 3.890 | 119.4 / 120.6 | 3/4 |
| Sycamore 33 | 8 scattered | 7.677 / 7.477 | 7.007 / 6.891 | 119.6 / 119.3 | 7/8 |
| Sycamore 36 | q0 clusters | 2.279 / 2.198 | 2.169 / 2.065 | 111.1 / 110.9 | 1/2 |
| Sycamore 36 | q52 clusters | 1.686 / 1.614 | 1.716 / 1.466 | 99.6 / 101.3 | 1/2 |
| Sycamore 36 | 4 scattered | 7.776 / 7.522 / 7.357 / 7.400 | 14.161 / 7.069 / 7.045 / 6.921 | 111.5 / 114.4 | 3/4 |
| 18-wire ring | q0 clusters | 0.0057 / 0.0054 | 0.0032 / 0.0031 | 8.4 / 8.5 | 1/2 |
| 18-wire ring | q17 clusters | 0.0058 / 0.0057 | 0.0032 / 0.0031 | 8.4 / 8.4 | 1/2 |
| 18-wire ring | 4 scattered | 0.0082 / 0.0083 | 0.0027 / 0.0025 | 8.3 / 8.4 | 3/4 |

The first group builds the plan. Every later group in these requests could reuse it. Across the seven Sycamore rows the median runtime fell by 3.6–13.2%. For eight scattered words at step 33 the median fell from 7.58 to 6.95 s, with peak RSS within 0.3 MiB. In the forced ring control the median fell by 43–68%. A single 14.16 s run at step 36 was much slower than its three repeats. Both binaries reported 16 assignments, 50,342,912 tree bytes, 4,194,304 retained bytes and 3.843 billion estimated operations per group on the diagnostic repeats. Timing dispersion limits the precision of the smaller differences.

## Independent amplitude check

Both versions returned all 50 requested positions across the ten cases, with identical complex f64 values between runs and versions, including repeated words in their original positions. Checks use complex amplitudes at the stored gate precision. The 53-wire reference uses [Cirq and Quimb](native_sliced_output_reference.py). The 18-wire ring uses a dense complex128 Cirq state vector.

| Circuit | Largest absolute error | Largest relative error |
|---|---:|---:|
| Sycamore step 33 | 8.77e-23 | 1.05e-14 |
| Sycamore step 36 | 7.03e-23 | 7.33e-15 |
| 18-wire ring | 1.88e-17 | 9.05e-15 |

The [original batch reference](sparse-query-reference-results.json) covers the first four scattered addresses. The eight-word case adds the following Cirq and Quimb reference amplitudes at step 33. Open q0 and fix all other wires with `native_sliced_output_reference.py 33 0 --base WORD` to reproduce each result.

| Additional address (hex) | Real | Imaginary |
|---|---:|---:|
| `0x16ce219d37ba48` | -7.0939049795974347e-09 | -1.0348787245705968e-08 |
| `0xa84ed39c2b71f` | -1.7844531724019704e-09 | 8.3681043432755678e-09 |
| `0x1c379a26d0854b` | 6.0591109805568869e-09 | -9.9584682936644956e-09 |
| `0x75db0ac4e6139` | 2.9914618719686582e-09 | -4.8939046370886189e-09 |

Reproduce the Rust measurements with the [sparse query harness](../../../crates/quantsim_core/src/core/compact/blocks/sparse_query_bench.rs) and commands in [Sparse batches of requested amplitudes](sparse-query-batches.md#reproduction). Use `QUANTSIM_TRACE_SUBBATCH_PLAN=1` for reuse counts.
