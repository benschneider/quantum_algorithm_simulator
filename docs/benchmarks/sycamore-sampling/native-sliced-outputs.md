# Sharing sliced contractions across output amplitudes

The earlier native sliced fallback accepted one basis address per call. The new path fixes the output bits shared by all requests and keeps the varying bits as tensor indices. Index slicing still splits large contractions into smaller pieces. Each piece can now contribute to several complex amplitudes. The planner prices the full set of varying-bit combinations, every cut assignment and the retained tensors before accepting the batch.

## Native measurements

The 53-wire seed-0 Sycamore template starts in the all-zero state. Each row asks for every combination on the listed wires, with the remaining output bits fixed at zero. The fixed comparison evaluates the same addresses one by one. One call includes planning and contraction. Peak RSS covers the whole test process, including the template and allocator. The 64 MiB allowance applies to modeled contraction workspace.

| Editor step | Varying wires | Amplitudes | Shared batch (s) | Fixed calls (s) | Peak RSS, batch / fixed (MiB) | Max relative difference |
|---:|---|---:|---:|---:|---:|---:|
| 33 | q0, q1 | 4 | 2.232 | 6.367 | 111.5 / 120.7 | 3.27e-15 |
| 36 | q0 | 2 | 1.181 | 2.153 | 107.1 / 118.6 | 4.85e-15 |
| 36 | q0, q1 | 4 | 2.031 | 6.565 | 100.9 / 122.3 | 4.95e-15 |
| 36 | q0, q52 | 4 | 2.149 | 4.404 | 78.6 / 119.2 | 4.85e-15 |
| 40 | q0, q1 | 4 | 11.866 | 20.098 | 109.0 / 103.1 | 9.79e-15 |
| 44 | q0, q1 | 4 | 6.854 | 30.544 | 114.3 / 127.0 | 7.44e-15 |
| 53 | q0, q1 | 4 requested | declined in 0.453 | — | 10.1 / — | — |

Measured 2026-12-09 on an Apple M1 Max, macOS 27.2.1, rustc 1.99.1 release, one Rayon worker. Each timing mode ran once in a fresh process. Peak RSS comes from macOS `wait4`. Concurrent machine activity affected absolute times. At step 40 sharing saved time and used about 6 MiB more peak memory. Step 53 reached the planner's limit and returned no amplitudes. These are selected complex amplitudes of ideal circuit prefixes.

## Independent amplitudes

The [Cirq and Quimb check](native_sliced_output_reference.py) constructs its own gates from the editor’s stored f32 angles. It contracts in complex128, fixes the other 51 outputs to zero and computes all four complex amplitudes for q0 and q1. The comparison includes complex phase.

| Step | Reference slices | Reference peak RSS (MiB) | Largest absolute error | Largest relative error |
|---:|---:|---:|---:|---:|
| 33 | 16 | 380.2 | 6.33e-23 | 5.34e-15 |
| 36 | 64 | 378.6 | 8.89e-23 | 8.16e-15 |

At steps 40 and 44 the independent planner estimated 162.7 and 31.3 billion operations respectively and declined both runs under its 20-billion limit. We retried step 44 with a 35-billion allowance, one BLAS worker, a 90-second deadline and a 1 GiB cap on the worker and its children. The new search chose a more expensive order (512 slices, 57.1 billion estimated operations) and declined before contraction. That attempt took 25.0 s and reached 569.9 MiB across the process tree. A second Cirq reference completed both depths by expanding each requested output backwards through the last three layers, then contracting just the required amplitudes at the earlier boundary. At step 40, six prefix addresses sufficed for the four outputs. At step 44, four sufficed. The calculation uses the stored f32 gate parameters, complex128 arithmetic and saved prefix trees independent of Rust. [Reference implementation](sparse_boundary_reference.py) · [Complex values and native comparisons](sparse-boundary-reference-results.json)

| Step | Earlier boundary | Reference time | Reference peak RSS | Largest relative error, four amplitudes |
|---:|---:|---:|---:|---:|
| 40 | 37 | 50.89 s | 297.6 MiB | 1.86e-14 |
| 44 | 41 | 22.55 s | 384.7 MiB | 3.04e-14 |

The step-40 reference allowed 64 MiB of modeled live tensor data. Step 44 allowed 128 MiB. Both searches allowed 35 billion modeled complex multiplications and retained every nonzero coefficient. To reproduce from this directory, use `python sparse_boundary_reference.py sparse-boundary-step40-plan.json 37 40 0 1 2 3` and `python sparse_boundary_reference.py sparse-boundary-step44-plan.json 41 44 0 1 2 3 --tensor-mib 128` with one BLAS worker.

At step 53 the final mixing layer acts on all 53 wires. Each one-wire matrix has two nonzero entries in its first row, so explicitly expanding the all-zero output bra through this layer would produce 2⁵³ terms. The row still factors into 53 one-wire rows at this boundary. The expansion limit protects this particular representation.

The native unit tests also compare every requested value with exhaustive internal-edge enumeration on a small complex tensor network. They cover high physical address bits, reordered and duplicate requests, and slicing a varying output and an internal index together.

## Reproduce

From the repository root, run each mode in its own process. The Rust timer excludes template loading. The test also compares the two modes in one process if `QUANTSIM_OUTPUT_MODE` is unset.

```sh
for mode in batch fixed; do
    RAYON_NUM_THREADS=1 QUANTSIM_BENCH_STEP=36 QUANTSIM_QUERY_WIRES=0,1 QUANTSIM_OUTPUT_MODE=$mode \
        cargo test --locked --release --all-features --manifest-path crates/quantsim_core/Cargo.toml \
        --lib native_sliced_output_benchmark -- --ignored --nocapture
done
```

For the independent reference, use the Cirq, Quimb and cotengra environment described in the [reference setup](README.md). From this directory run `python native_sliced_output_reference.py 36 0 1`. The script reports its estimated operations and defaults to a 20-billion limit. The step-44 retry used `--max-work 35000000000`.
