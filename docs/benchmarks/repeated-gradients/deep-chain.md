# Profiling the eight-round canonical MPS gradient

December 4, 2026. The 128-qubit, eight-round chain from the [selector sweep](tuned-gradients.md) uses canonical MPS at baseline commit `d845f84`. Each of the two seed-443 parameter vectors has 1,024 independent Ry angles. Each evaluation returns the energy of all 192 weighted local Pauli terms and every derivative.

## Where the time goes

The table shows mean wall-clock milliseconds across the two measured bindings after warm-up, with one native worker. Stage totals are exclusive across rows. The instrumented wrap around the complete evaluator also includes small timer and loop overheads.

| Stage | Committed evaluator (ms) | With environment reuse (ms) |
|---|---:|---:|
| Gradient contractions at rotation checkpoints | 3,404.3 | 61.7 |
| Reverse two-site gates between neighboring MPS sites | 858.0 | 857.1 |
| Other reverse gates | 55.8 | 52.4 |
| Applying the observable, energy and norm | 24.6 | 24.2 |
| Forward gates and checkpoint copies | 11.8 | 12.1 |
| **Whole evaluation** | **4,355.1** | **1,008.0** |

For each binding, the original reverse pass scanned all 64 paired sites for each of 531 rotation groups. Building the right-hand environments alone averaged 2,217 ms. Local center products and contractions for both physical bits also ran on all 33,984 site visits, even when a group needed just one derivative.

The replacement keeps partial products from each end of the chain. A local gate invalidates products containing its site. An inter-site gate may move the orthogonality center and refactor other tensors, so it invalidates both caches completely. Each checkpoint computes only the missing products required by its actual Ry wires. In these two bindings that took 746 prefix products, 504 suffix products and 773 local centers apiece. The arithmetic order within each product is preserved.

The left and right extensions are independent. When both have at least four missing products, native builds can submit them to the Rayon pool together. Five groups per binding qualified in the eight-worker profile. Those joins occupied just over 2 ms in total per binding. WebAssembly uses sequential extensions. The retained pivoted QR inside the reverse two-site gates averaged 444 ms after reuse, and moving the center averaged 193 ms. Both figures are included in the two-site-gate row.

[Baseline stage counts and times](deep-chain-profile.csv) · [Environment-cache stage counts and times](deep-chain-profile-post.csv) · [Profile replay](deep-chain-profile.py)

## Parallel factorization

After the environment-cache experiment, the native QR kernel was also timed in isolation and on the same two circuit bindings. At 12,288 matrix entries the kernel can enter the current Rayon pool once per factorization. For a large trailing matrix each reflector updates up to four disjoint column blocks. Their maxima are combined in column order, retaining the first tied pivot. Building retained Q can use independent column blocks as well. Smaller work and WebAssembly use the serial calculation. The rank cutoff and order of reflectors applied to each column are shared across worker counts.

On the same cached evaluator, enabling the selected QR implementation changed three-trial medians from 987.5 to 992.5 ms at one worker, 985.9 to 907.4 ms at two, 989.2 to 831.3 ms at four, and 997.9 to 932.8 ms at eight. The original finer-grained implementation spent more time at eight workers than serial; entering the pool once per factorization and using larger blocks improved the measured result. [Paired QR and circuit trials](deep-chain-qr-trials.csv) · [Dispatch thresholds and variants](deep-chain-qr-dispatch.csv)

## End-to-end replay

Apple M1 Max, 32 GB, eight performance cores and two efficiency cores. Each configuration ran in three fresh processes with interleaved trial order. Each process warmed the plan once, then timed both changed parameter vectors. The time is the median per energy plus full gradient. RSS is the largest whole-process peak across the three trials, including warm-up. All jobs selected canonical MPS.

| Evaluator | Native workers | Eight rounds (ms) | Peak MiB | Six rounds (ms) | Peak MiB |
|---|---:|---:|---:|---:|---:|
| Committed baseline | 1 | 4,218.90 | 69.97 | 434.35 | 25.33 |
| Cached environments and updated QR | 1 | 989.59 | 69.41 | 72.29 | 25.02 |
| Cached environments and updated QR | 2 | 903.52 | 69.17 | 72.36 | 25.08 |
| Cached environments and updated QR | 4 | 823.72 | 71.25 | 72.39 | 25.14 |
| Cached environments and updated QR | 8 | 939.43 | 71.02 | 72.91 | 25.72 |

Four workers gave the shortest eight-round median. Increasing the pool to eight workers added overhead for these matrix sizes. The six-round control benefited from cached contractions and had essentially flat runtime as the worker count increased. [Individual timings and memory](deep-chain-trials.csv)

## Accuracy reference

For this circuit each controlled gate has an exact sum of two product operators. An independent spatial contraction assigns one binary index per gate crossing a physical cut, multiplies single-wire operators in time order and differentiates each local Ry analytically. Eight alternating rounds require at most four such indices on a cut, giving maximum bond dimension 16 in this reference. The target calculation uses complex128 and the derivative of the normalized energy. An eight-wire version of the same generator was checked against a 60-digit full-register evaluation at both bindings. [Reference implementation](deep_chain_reference.py)

Both target energies and all 2,048 target gradient components matched the committed evaluator bit for bit at every worker count, as did both six-round energies and all 1,536 control derivatives. Against the independent complex128 spatial reference, the worst absolute discrepancy on the target was 5.16 × 10⁻¹⁴ for energy and 4.62 × 10⁻¹⁴ for a derivative. Against the smaller full-register 60-digit reference, the spatial calculation agreed within 1.24 × 10⁻¹⁶ for energy and 5.72 × 10⁻¹⁶ for derivatives. [All numerical checks](deep-chain-checks.csv) · [Independent per-binding errors](deep-chain-reference.csv)

## Replay

From the repository root, the following commands run the baseline profile, the profile after environment reuse, and the independent matched benchmark.

```sh
python3 docs/benchmarks/repeated-gradients/deep-chain-profile.py /tmp/qs-deep-baseline.csv
python3 docs/benchmarks/repeated-gradients/deep-chain-profile.py /tmp/qs-deep-cache.csv --post
python3 docs/benchmarks/repeated-gradients/deep_chain_bench.py /tmp/qs-deep-bench --reference
```
