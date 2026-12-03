# Generator entropy at the 5 GB boundary

On the four-phase graph with one final Hadamard, **39,137,536 generator bits fit on all 12 random masks**. That is a dense graph on 6,256 qubits. Median peak process memory was 4.647 GB. The largest individual success was **39,162,564 bits**, on 6,258 qubits. A separate 100-qubit signed-star control reached its memory boundary at 126 bits.

| Four-phase graph width | Generator bits | Completed | Median peak RSS on completions |
|---:|---:|---:|---:|
| 100 | 10,000 | 1/1 | 3.98 MB |
| 1,024 | 1,048,576 | 1/1 | 0.128 GB |
| 4,096 | 16,777,216 | 1/1 | 2.052 GB |
| 6,256 | 39,137,536 | 12/12 | 4.647 GB |
| 6,257 | 39,150,049 | 6/12 | 4.648 GB |
| 6,258 | 39,162,564 | 1/12 | 4.648 GB |
| 6,259 | 39,175,081 | 0/12 | — |

![Measured memory boundaries for the wide four-phase graph and fixed 100-qubit star](phase-capacity.png)

The [equal-gate graph controls](phase-edge-outliers.md) and [matched star schedules](star-outliers.md) isolate the causes of the two memory boundaries.

## What the bits count

At width `n`, the generator draws one fair sign per wire and two independent bits for each of the `n(n−1)/2` pairs. Those bits select the pair phase from 1, i, −1 and −i. This gives exactly `n²` random bits. Distinct settings label distinct ideal states. The relative phases at one-bit basis addresses recover the wire signs, then the two-bit addresses recover the pair phases. The fixed terminal H is reversible. The bit count measures the Shannon entropy of this input ensemble. The 5 GB cap covers the circuit objects, simulation workspace, and readout in a single process.

At 6,256 qubits the packed random choices occupy 4.89 MB. The benchmark authors one primitive per circuit step, matching the earlier sweep, with two positive quarter turns for a −1 edge. This produced a median 19.58 million gates. Immediately before simulation, live heap was already 3.943 GB. Median evolution then took 3.18 s.

A diagnostic replay of mask 0 on 6,258 qubits recorded 14,680,064 distinct edges in the phase builder's hash table when it needed to grow. The allocator had 4,363,514,268 live bytes and refused a request for 838,860,808 more. Together they exceed the decimal 5 GB budget. This explains how a run can stop while its measured resident peak is below 5 GB. At the same generator bit count, masks can assign different numbers of zero edges and different numbers of gates.

## Holding the register at 100 qubits

The four-phase generator has exactly 10,000 available bits at this width. For a second boundary test we kept the signed star at 100 qubits and applied final H gates to the hub and four leaves. This exceeds the four-target compact phase limit. All twelve 26-edge stars fit, with 126 generator bits and 4.298 GB median peak RSS. All twelve 27-edge stars, with 127 bits, hit the guard while joining a dense group. The all-positive control hit the same guard at 27 edges with zero random bits. [Fixed-width measurements and analytic checks](five-h-boundary.md)

## Verification and replay

Measured on December 2, 2026, using the production simulator in `4c78da1`, native release on Apple M1 Max, one Rayon worker and decimal GB. Each width and mask ran in its own process with the original live-heap and large-allocation guards. An external RSS monitor and the OS high-water mark also checked the process budget. Masks use random bytes from the operating system. Increasing the width preserves the existing wire signs and pair weights for each mask. The CSV records the SHA-256 of each mask file.

The wide worker checked eight complex amplitudes against an independent phase sum at 100, 512 and 1,024 qubits. At the boundary, individual flat-state amplitudes fall below the floating-point range. Each successful circuit produced 256 full-register shots. For each shot where the measured exterior wires mathematically force the hub outcome, the worker checked that outcome directly from the authored pair phases. All 3,294 forced hub outcomes across the 26 completed wide-graph trials matched. The five-H star also passed 208 independent amplitude checks using all 32 terms for the final H layer.

Replay from the repository root on macOS. The driver reuses the masks in `target/entropy-capacity-masks` and skips finished width/mask pairs when appending to the same output file. On another machine, copy that mask directory for an exact replay or generate fresh masks and choose a new output file.

```sh
cargo build --release --locked --manifest-path docs/benchmarks/entropy-budget/Cargo.toml --target-dir target --example phase_capacity
python3 docs/benchmarks/entropy-budget/run-phase-capacity.py 100 512 1024 2048 4096 6144 6240 6272 6400 6656 --output /tmp/phase-capacity.csv
python3 docs/benchmarks/entropy-budget/run-phase-capacity.py 6256 6257 6258 6259 --masks 0 1 2 3 4 5 6 7 8 9 10 11 --output /tmp/phase-capacity.csv
```

[Wide graph trials](phase-capacity.csv) · [Fixed-width star trials](five-h-boundary.csv) · [Previous 100-qubit sweep](indexed-5gb-trials.csv)
