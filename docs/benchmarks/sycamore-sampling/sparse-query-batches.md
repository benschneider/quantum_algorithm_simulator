# Sparse batches of requested amplitudes

Four widely separated addresses can vary on dozens of wires. Computing every combination of the varying bits would then produce a much larger table than the four requested complex amplitudes. This experiment measures how the bounded native block route handles two patterns at the imported gate precision.

- **Two clusters.** With `M = 2^n − 1`, request `[M, 0, M ^ 1, 1, 0]`. Each pair differs on q0, and the repeated zero tests the result order.
- **Reversed clusters.** Reverse the wire numbering of the first request. The two words within a cluster now differ on the highest-numbered wire.
- **Scattered.** Request zero and the low n bits of `0x15555555555555`, `0x0ccccccccccccc` and `0x123456789abcde`. Each word is looked up once.

All three patterns were tested on the calibrated 53-wire Sycamore circuit and a separate 18-wire ring with four rounds of Rx/Ry and CX/controlled-phase gates. We also forced the sliced fallback on the ring to test it against an independent dense Cirq state vector. The ring is also admitted by the unsliced block selector. The public dispatcher selects Compact for the clustered ring query.

## Sycamore measurements

All six original bounded calls declined. The new public calls selected Blocks. Every row has four distinct words. The old column measures time to decline. The other columns measure completed amplitudes. The fixed comparator uses four independent bounded calls with the same binary as the public batch.

| Step | Addresses | Old decline (ms) | Public batch (s) | Four fixed (s) | Peak RSS, batch / fixed (MiB) | Max relative error vs fixed | Max relative error vs Cirq |
|---:|---|---:|---:|---:|---:|---:|---:|
| 33 | q0 clusters | 12.1 | 2.338 | 4.311 | 109.6 / 118.9 | 7.33e-15 | 7.91e-15 |
| 33 | q52 clusters | 12.8 | 2.883 | 7.448 | 93.8 / 120.0 | 3.02e-15 | 1.05e-14 |
| 33 | Scattered | 12.3 | 4.967 | 4.843 | 121.3 / 119.4 | 0.00e+00 | 4.98e-15 |
| 36 | q0 clusters | 24.9 | 2.899 | 6.747 | 112.6 / 123.0 | 7.34e-15 | 7.33e-15 |
| 36 | q52 clusters | 25.4 | 1.964 | 4.303 | 99.5 / 119.0 | 5.40e-15 | 3.98e-15 |
| 36 | Scattered | 29.2 | 7.675 | 6.068 | 111.4 / 119.0 | 4.95e-15 | 5.67e-15 |

The [independent Cirq and Quimb calculator](native_sliced_output_reference.py) evaluated all six public batches at the editor’s stored gate precision. For scattered requests we ran it once per fixed base with q0 open and compared the requested entry. All 28 returned positions, including duplicates, agree in real and imaginary parts. [Individual values and errors](sparse-query-reference-results.json)

Standalone four-word batches at steps 44 and 53 still declined within the shared work allowance on both the q0 clusters and scattered pattern (0.20–0.46 s, less than 11 MiB peak RSS). The old gate orders and 64 MiB modeled contraction workspace were retained.

Each fresh process mode was timed once per row. Concurrent host load makes the individual speed ratios approximate. The two clustered patterns shared work and completed faster at both depths. The scattered pattern served four singleton groups, so its gain was admission under one bounded request. Its two timings exceeded the scalar comparator.

## Non-Sycamore control

On the 18-wire ring, the public dispatcher selected Compact in all three patterns (1.96–2.43 ms). The old and new unsliced block routes also accepted all three. The old sliced fallback declined all three; the new sliced fallback returned all words in 5.76–8.71 ms, below 8.5 MiB process RSS. Against a dense complex128 Cirq state vector with q0 least significant and angles rounded to the stored f32, the new sliced fallback had a maximum absolute error of 1.88e−17 and relative error of 9.06e−15. The existing Compact route had errors of 1.29e−9 absolute and 5.86e−7 relative across the same set. These timings and errors refer to distinct routes.

## Reproduction

From the repository root, use one fresh process per setting. `fixed` computes each distinct word once and restores the requested order. `bounded` runs the guarded block selector. `sliced` invokes its sliced fallback directly. Run `public` only for a case previously admitted by `bounded`: it goes through the ordinary public amplitude API, whose alternatives can have higher resource requirements.

```sh
QUANTSIM_QUERY_CASE=sycamore33 QUANTSIM_QUERY_PATTERN=clusters QUANTSIM_OUTPUT_MODE=bounded \
  RAYON_NUM_THREADS=1 cargo test --release --all-features --locked \
  --manifest-path crates/quantsim_core/Cargo.toml --lib sparse_address_batch -- --ignored --nocapture
```

The timer includes planning, contraction and result construction, and excludes template loading. Peak RSS is the process high-water mark from macOS `wait4`, including the loaded circuit and test harness. Measurements on 2026-12-09 use one native worker in a release build on an Apple M1 Max. Absolute wall times depend on host load.
