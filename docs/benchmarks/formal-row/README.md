# Packed-row experiment

The candidate accumulates even and odd crossing masks independently, merges them and takes parity once. The scalar reference inspects each original target Z bit and pivot X bit to compute the phase. The experiment originally included a machine-checked argument for arbitrary lengths. The maintained Rust replay checks finite inputs.

## Rust replay

Run from the repository root:

```sh
rustc --edition 2021 --test -O docs/benchmarks/formal-row/row_checks.rs -o target/row-checks
target/row-checks
```

[The checks](row_checks.rs) exercise all single-qubit Pauli triples and phases plus deterministic packed rows at 16 lengths from zero to 321 words, including odd tails. They compare the [two-lane candidate](two-lane.patch) and the [fused candidate](../formal-fusion/fusion.patch) with a bitwise reference.

## Runtime measurement

Both release builds used the same consuming index constructor, quadratic index feature and saved circuits on the M1 Max. Timing starts after evolution and excludes readout. Each pair of trials alternated engine order in fresh processes. Correctness runs separately compared 2,048 exact amplitudes and 64 ordered seed-53 shots per circuit between builds. [Individual timings](timings.csv)

| Circuit | Qubits | Pairs | Current median (ms) | Two lanes (ms) | Candidate / current |
|---|---:|---:|---:|---:|---:|
| ghz | 20,480 | 5 | 19.175 | 18.887 | 0.98× |
| scrambled | 512 | 17 | 0.420 | 0.759 | 1.81× |
| scrambled | 2,048 | 13 | 10.512 | 10.453 | 0.99× |
| scrambled | 10,240 | 7 | 1,227.078 | 2,156.570 | 1.76× |
| scrambled | 20,480 | 3 | 9,589.486 | 16,590.307 | 1.73× |

The wide scrambled regressions rule out this candidate on the tested hardware. Standalone optimized arm64 assembly for the existing Rust loop already contains four vector parity accumulators and paired SIMD loads. That observation explains why source-level dependency depth is a poor ranking metric here. The exact contribution of instruction selection within the inlined benchmark remains unmeasured.
