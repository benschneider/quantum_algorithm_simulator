# Converting a compact Clifford-diagonal prefix to dense amplitudes

On the seed-53 mixed circuit, exporting the 22-wire preparation with the affine-support method took 11.50 ms, down from 755.89 ms for one compact lookup per address. Running the same dense tail brought the total to 1,334.77 ms. The full-support quadratic method exported in 8.01 ms. Its end-to-end times overlapped the affine method in these five runs. Both methods reproduced every scalar-handoff amplitude and dense shot in order. The existing grouped sampler produced a different sequence for the same seed. [Measurements](bulk-handoff-trials.csv) · [Verification](bulk-handoff-checks.csv)

| Method | 18 wires, export ms | 18 wires, total ms | Peak MiB | 22 wires, export ms | 22 wires, total ms | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| Grouped from gate 1 | — | 78.61 | 8.19 | — | 1,541.99 | 88.28 |
| Dense from gate 1 | — | 78.94 | 5.75 | — | 1,543.14 | 50.81 |
| Scalar compact → dense | 43.49 | 110.81 | 7.94 | 755.89 | 2,089.18 | 83.02 |
| Affine-support export → dense | 0.74 | 68.02 | 7.97 | 11.50 | 1,334.77 | 83.02 |
| Full-support quadratic export → dense | 0.56 | 67.95 | 7.98 | 8.01 | 1,343.65 | 83.03 |

The 18-wire circuit uses 40 preparation gates and 225 mixed gates. The 22-wire circuit uses 49 preparation gates and 275 mixed gates. The preparation creates Bell pairs, scrambles them with Clifford gates, and adds a layer of T gates. All three conversions happen immediately before the first Ry of five Ry/Rz/CX rounds. The affine exporter walks the supported addresses in Gray order. The benchmark-only quadratic exporter recovers the full-support Clifford phase polynomial, combines low and high address blocks and reuses amplitudes with the same phase and diagonal gate operands. Its table admits up to 12 distinct suffix wires. Polynomial recovery, table construction and allocation are included in the export time. [Affine exporter](../../../crates/quantsim_core/src/core/stabilizer/diagonal/export.rs) · [Quadratic exporter](bulk_frame.rs)

Each cell is a median from five fresh, single-worker release processes on arm64 macOS, December 3, 2026. The runner shuffles method order within each trial. Total time includes solver initialization, any compact-prefix planning and conversion, tail evolution and the original 256 complex-amplitude lookups. Gate parsing, writing answers and the separate verification runs are outside the timer. Peak RSS is the process high-water mark. The dense run returns a state vector and probabilities. The handoff also retains the input vector during dense execution. Direct dense used 32.20 MiB less peak RSS than the affine handoff at 22 wires. Grouped uses complex f64 amplitudes, while the dense routes use complex f32.

At both widths we compared every complex f32 bit at conversion and after the full dense tail against scalar export, including phase and signed zero. Both methods had zero mismatches across 262,144 amplitudes at 18 wires and 4,194,304 at 22 wires. With dense sampling at seed 42, both reproduced all 256 ordered scalar-handoff shots at each width. Against automatic grouped sampling the same 256-shot comparisons gave zero ordered matches at either width. The independent Qulacs 0.6.14 comparison on 256 physical amplitude probes gave worst absolute errors of 2.65e-9 or less at 18 wires and 7.87e-10 or less at 22 wires across all routes. These timings cover one circuit seed per width and one conversion point. [Benchmark worker](bulk_handoff.rs) · [Runner](bulk_handoff.py)

Replay from the repository root in a Python environment with NumPy and Qulacs installed.

```sh
python docs/benchmarks/mixed-boundary/bulk_handoff.py /tmp/quantsim-bulk-handoff
```
