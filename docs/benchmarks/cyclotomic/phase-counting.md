# Counting interference paths by phase

This experiment asks for individual complex amplitudes of zero-input circuits containing H, CX and ZPow gates. When each ZPow exponent is a multiple of one quarter, every path has the same magnitude and one of eight phases. The exact counter stores eight integer multiplicities. For example, a path at phase 0 and a path at phase π cancel in the amplitude even though both contribute to the counts. Family 378 motivated testing counting as a representation. The implementation here uses binary variable elimination. [Manuscript scope](https://github.com/openai/math/blob/main/lean/docs/378.md) · [Counter](phase_count.py)

## Which bits actually need summing?

Each H introduces a path bit and contributes a sign determined by its input and output. CX updates wire labels by XOR, so the final wire values are linear functions of the path bits. Solving these equations for a requested output leaves a smaller set of free bits. The solver eliminates a bit by multiplying the factors that depend on it and summing its two assignments. It chooses the bit that yields the smallest combined table at each step and declines tables wider than 16 bits. One can run exactly the same order with complex128 entries to measure the cost of the integer arithmetic.

The symmetry pass searches for flips of free bits that preserve every non-sign phase. For the signs contributed by Hadamards it allows cancellations across gates. The derivative of a quadratic binary sign under a flip is affine. Gaussian elimination finds flips whose derivative is independent of the internal bits. The remaining sign can depend on the requested output. A negative sign pairs each path with its opposite and certifies an exact zero. A positive sign lets us fix one bit for each independent flip and multiply the answer by the number of equivalent assignments. These identities also apply to continuous ZPow angles when their controlling parities are invariant. The complex variant accepts such angles. The integer variant requires eighth roots of unity. [Symmetry calculation](phase_symmetry.py)

For counting, eight base-B digits hold a histogram, with B larger than the total number of remaining paths. Multiplying two packed integers modulo B⁸−1 adds phases modulo eight. Counts cannot overflow a digit because the eliminated variables of the two factors are disjoint. Opposite bins cancel in integer arithmetic before conversion to a complex amplitude. The final conversion uses the algebraic conjugate to preserve small differences between an integer and a multiple of √2.

## Cost on matched circuits

Each circuit has two complete H layers around a network of parity phases. Every wire participates in exactly three CX–T–CX edge gadgets. At a given width only the interaction graph changes. The batch contains 16 basis addresses. Times are medians of three single-threaded fresh processes on Apple silicon. Each RSS column shows the highest process peak across those trials. The complex control uses the same Python elimination order as the integer counter. Quantsim uses its public native Rust planner.

| Circuit | Wires | Gates | Quantsim ms | Count ms | Count with symmetry ms | Complex with symmetry ms | Peak MiB, Quantsim / count with symmetry |
|---|---:|---:|---:|---:|---:|---:|---:|
| Disjoint groups of four | 20 | 130 | 0.19 | 8.01 | 1.36 | 1.13 | 6.8 / 29.4 |
| Periodic ladder | 20 | 130 | 0.62 | 9.93 | 4.65 | 3.85 | 7.3 / 29.3 |
| Shuffled cubic graph | 20 | 130 | 0.60 | 10.60 | 5.39 | 3.55 | 7.3 / 29.4 |
| Periodic ladder | 64 | 416 | 1.82 | — | 22.55 | 15.54 | 8.0 / 29.7 |
| Shuffled cubic graph | 64 | 416 | 4.01 | — | 522.82 | 19.02 | 11.5 / 33.3 |
| Periodic ladder | 128 | 832 | 3.28 | — | 60.07 | 35.80 | 8.8 / 29.8 |
| Shuffled cubic graph | 128 | 832 | 458.45 | — | declined | declined | 58.2 / 29.8 (decline) |

The ladder needs only four indices in the largest table after symmetry reduction at every wide size tested. The 64-wire shuffled graph needs 14. Computing on that table with Python integers costs 27.5 times as much as the same elimination with complex128. At 128 wires this order exceeds the 16-index research cap. [Full 8–20 wire sweep](count-sweep.json) · [Wide ladders](count-wide.json) · [Wide shuffled graphs](count-wide-shuffled.json)

Each component allows simultaneously flipping its input bits because its edge phases depend only on their differences. An output with odd parity on any component therefore has exactly zero amplitude. At 20 wires those tests reject 13 of 16 requests on the disjoint graph and eight on each connected graph. For a control in which all 16 addresses pass, the integer time on the ladder goes from 9.65 to 8.77 ms, and on the shuffled graph from 10.76 to 9.74 ms. Most of the improvement for mixed queries comes from certifying zero before contraction. [All-allowed control](count-sweep-supported.json)

Through 20 wires, the largest absolute difference between the symmetry-reduced count and independent dense complex128 evolution was 7.29 × 10⁻¹⁶. On the wide ladder the independent reference uses a four-state rung transfer with 70 decimal digits before conversion to binary64. Across 32, 64 and 128 wires, the worst relative difference on the tested nonzero amplitudes was 2.11 × 10⁻¹⁶ for counting and 2.46 × 10⁻¹⁴ for public Quantsim. On the shuffled graphs a separate implementation contracted the edge factors directly with opt_einsum. It checked every requested value including all 16 at 128 wires. Both wide references were cross-checked against dense evolution at 8, 12 and 20 wires. These are indexed amplitude queries; the experiment did not generate samples.

## Verification and reproduction

The tests compare every individual bin with literal path enumeration on 70 seeded circuits, including intermediate Hadamards. They exercise 80 free bits, nearly cancelling algebraic numbers, and an output whose zero certificate succeeds before the factor-width limit. A three-wire test changes all three pair angles and then adds a single on-site phase. The certificate disappears when that gate breaks the symmetry. All eight outputs agree with an independent direct sum. [Tests](test_phase_count.py)

Use a Python environment with NumPy, mpmath, opt_einsum and psutil for the runs below. The Rust worker uses the public amplitude API. RSS covers each worker process including its runtime. Timings in the tables include planning and all requested amplitudes after input decoding. The raw results also record worker wall time including startup.

```sh
cargo build --release --locked -p quantsim_core --example phase_count_lookup
cd docs/benchmarks/cyclotomic
python -m unittest test_phase_count
python count_sweep.py --output count-sweep.json
python count_sweep.py --widths 20 --query-set supported --output count-sweep-supported.json
python count_wide.py --output count-wide.json
python count_wide.py --layout shuffled --output count-wide-shuffled.json
```

## Using only the zero certificate with the public solver

We also gave the surviving addresses to the Rust solver and restored certified zeros in their original positions. On the 128-wire shuffled circuit, eight of sixteen queries survived. The median native lookup took 455.62 ms for all sixteen. Python certification followed by the smaller native lookup took 284.14 ms of combined compute. Even with separate process launches and data transfer, serial wall time fell from 480.33 to 410.37 ms. With all sixteen outputs symmetry-allowed, compute times were within trial variation and serial wall time increased from 458.93 to 560.27 ms. On the cheaper mixed 128-wire ladder batch the compute times were 3.31 and 4.91 ms. These are five fresh trials per route. The eight configurations contain 128 requested values checked against the independent references.

This experiment gives a reason to price a zero certificate before expensive indexed readouts. The evaluator lives in the benchmark harness. Calibrated Sycamore fSim transitions fall outside its supported gates. [Matched hybrid measurements](count-hybrid.json) · [Reproduction script](count_hybrid.py)

## Native batched amplitude lookup

The Rust block solver now tracks signed Pauli symmetries through the actual gates. A surviving diagonal symmetry fixes the parity of a subset of output bits. Any address with the opposite parity has exactly zero amplitude, so the solver can skip that contraction. Gates that break a symmetry discard the corresponding constraint. This works with edited circuits and partial prefixes.

Five paired trials per case used fresh native processes. Compute time includes planning and lookup. Peak memory is resident memory for the worker process.

| Circuit and requested outputs | Before | With parity checks |
| --- | ---: | ---: |
| 128-wire shuffled graph, 8 of 16 forbidden | 591 ms | 380 ms |
| Same graph, all 16 forbidden | 572 ms | 0.61 ms |
| Same graph, all 16 allowed | 593 ms | 601 ms |
| 128-wire ladder, 8 of 16 forbidden | 5.10 ms | 5.02 ms |
| Calibrated 53-wire Sycamore, step 33, 5 addresses | 2.59 s | 2.65 s |

For the mixed shuffled batch, whole-process wall time fell from 624 to 411 ms and peak RSS went from 60.6 to 59.7 MiB. When all outputs were forbidden, peak RSS fell from 62.1 to 7.1 MiB. All 154 requested entries across eleven cases were checked against references. The 48 certified zeros were returned exactly. The five Sycamore values were bit-identical between builds and agreed with Cirq within 7.91 × 10⁻¹⁵ relative error. This experiment extended neither the verified Sycamore depth nor its sampling fidelity. [Raw trials](count-native.json) · [Paired runner](count_native.py)
