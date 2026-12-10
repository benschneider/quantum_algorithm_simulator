# Native block ordering for batches of output amplitudes

A batch that varies six output bits asks for 64 complex amplitudes. All its other output bits are fixed. Does charging the greedy order search only for the six varying bits help it choose which contractions to share?

**Keep the original unsliced ordering.** Pricing only varying output bits helped two clustered batches on the 53-wire Sycamore prefix, but doubled runtime when six output bits were spread across the chip. Even at step 24, changing the pair of queried wires reversed the result.

## Repeated lookup time

Each entry gives the median of six repeated calls in milliseconds. The last column gives the largest observed process peak RSS in MiB for the original and varying strategies. The CSV also contains first-call timings and all memory measurements.

| Circuit | Varying output wires | Original (ms) | Varying (ms) | Interleaved (ms) | Extended (ms) | Original / varying RSS (MiB) |
|---|---|---:|---:|---:|---:|---:|
| 18-wire ring | 0–5 | 0.099 | 0.076 | 0.077 | 0.094 | 8.6 / 8.4 |
| 18-wire ring | 0, 3, 6, 9, 12, 17 | 0.090 | 0.081 | 0.080 | 0.110 | 8.5 / 8.4 |
| Sycamore, step 24 | 0, 52 | 1.63 | 1.27 | 1.30 | 1.66 | 13.9 / 11.6 |
| Sycamore, step 24 | 24, 25 | 1.34 | 2.07 | 1.49 | 1.49 | 11.8 / 14.2 |
| Sycamore, step 29 | 0–5 | 374 | 198 | 293 | 512 | 73.7 / 101.9 |
| Sycamore, step 29 | 23–28 | 479 | 170 | 787 | 691 | 94.4 / 82.4 |
| Sycamore, step 29 | 0, 9, 17, 26, 38, 52 | 853 | 1,742 | 2,152 | 1,077 | 85.9 / 88.7 |

Host load varied, particularly during the interleaved and extended sweeps. An additional alternating-binary check at step 29 reproduced the interleaved regression on the scattered batch (2,140–2,142 ms, original 846–849 ms) and its gain on q0–5 (287–289 ms, original 369–370 ms). On q23–28 it took 467–473 ms, close to the original 469–475 ms. The extended search produced bitwise-identical amplitudes to the original on all 17 cases. In alternating-binary checks both clustered batches also took similar time. These data do not establish a speedup from extending the search.

All returned amplitudes agreed with independent references. Across all four strategies, maximum absolute / relative errors were 3.01 × 10⁻¹⁸ / 6.67 × 10⁻¹⁴ on the ring and 3.90 × 10⁻²² / 1.61 × 10⁻¹³ on Sycamore. These checks cover the queried amplitudes of each prefix. They do not measure full-circuit sampling or XEB fidelity.

## Matched benchmark

The 53-wire cases use the first 24 and 29 editor steps of the Sycamore sampling template. A separate 18-wire ring uses four rounds of local Rx/Ry gates followed by alternating nearest-neighbor CX and fractional controlled-Z gates. Each query batch enumerates every combination on the listed wires. The remaining bits use the address `0x12adfb4480db3` truncated to the circuit width.

The [Rust probe](../../../crates/quantsim_core/src/core/compact/blocks/native_query_bench.rs) calls the bounded block route directly. A declined circuit returns no amplitudes. All 17 cases were admitted. Each release binary ran on an Apple M1 Max in three fresh processes per case with one Rayon worker. The first call includes planning and evaluation. The next two calls repeat the same addresses and may reuse the plan. Peak RSS is the process high-water mark across all three calls, including circuit data, caches and test harness. Circuit loading is outside the timed calls.

The original strategy uses the candidate ordering from `528edc7`. The varying strategy changes the greedy pair-priority mask to count only output bits that change in the batch. The interleaved strategy divides the existing search between both priorities. The extended strategy first searches the original candidates and then considers additional varying-bit candidates within the estimated search budget. Each variant uses the same gates, output addresses, execution code and admission limits.

The [per-process measurements](native-query-orders.csv) include all three call timings, peak RSS and the maximum amplitude errors. The 53-wire reference constructs the gates independently with Cirq and contracts small windows using cotengra and NumPy. The ring reference uses Cirq's dense complex128 state vector with q0 as the least significant bit. Both use the editor's f32 gate parameters. See the [Sycamore reference generator](native_batch_reference.py).

Through the public amplitude API the production order selected Blocks for all twelve Sycamore batches at steps 24 and 29. All 408 returned positions matched the independent reference within 1.11 × 10⁻¹³ relative error.

To run one case from the repository root:

```sh
RAYON_NUM_THREADS=1 QUANTSIM_QUERY_CASE=sycamore29 QUANTSIM_QUERY_WIRES=0,1,2,3,4,5 \
  cargo test --locked --release --all-features --manifest-path crates/quantsim_core/Cargo.toml \
  --lib core::compact::blocks::native_query_bench::bounded_output_queries -- --exact --ignored --nocapture
```
