# Share the input Clifford frame across joint parity moments

5 December 2026 · experimental Quantsim core on a451a74 · macOS arm64

The [joint planner](README.md) identifies independent groups in the measured distribution. Previously each moment inside each group started a fresh scan of the full physical circuit. The partitioner had already performed the Clifford transformations needed for those scans. The new builder retains their results and the independent flip directions found during partitioning. Each moment then works in the coordinates of the directions it uses. The final contraction and probability transform are unchanged. This optimization is shared by the joint probability and [noisy sampling](SAMPLING.md) APIs.

## What information is sufficient?

In the input Clifford frame, write each measured operator or rotation generator as iᵖ Xˣ Zᶻ. Choose independent original flip masks as the columns of B, and write x = Bc for each label. Every address reached from zero by applying these operators is of the form Bt. On that subspace the operator flips t by c and contributes the phase iᵖ (−1)^(z·Bt). The reduced operator therefore has flip mask c, sign mask Bᵀz, and the same phase p. Each matrix entry needed for the new sign masks is a binary pairing zᵢ·xⱼ. The same pairings determine the extra sign when multiplying measured operators. This retains relative phases, including products involving Y operators. The argument is independent of physical wire order or density. It applies to the operator family on the specified input.

The planner retains the flip coordinates from elimination, calculates the pairings once, and releases the physical frame columns. For a particular moment it multiplies the selected output labels in that frame. It XORs their anticommutation bits to test each rotation against the product, then retains earlier rotations that can affect an already retained label. A rotation commuting with every measured label and relevant later rotation in the joint scan cannot become relevant in the restricted scan. Local operators keep their original order, parameter slots and scales. The builder copies only coordinates used by the product or its active rotations, walking set bits to construct local columns. This step is important on sparse high-rank inputs. A first prototype scanned the entire label-by-coordinate rectangle, increasing setup time on the 256-direction control. The sparse version avoids that regression without an encoding-specific selector.

The induced linear constraints have the same solutions as the physical constraints, and the phase pairings and anticommutation tests agree. The existing response planner consumes the reduced frame. Floating-point agreement is checked separately because mathematical equivalence alone does not guarantee identical rounding. The supplied physical parity masks still determine readout attenuation through their XOR weight. The ideal plan used for sampling skips this physical weighting step. Its separate noise map is unchanged. The method fits within the existing 511-label limit and moment budget and does not extend the size of a tractable inseparable table. Related [Clifford-frame simulation work](https://arxiv.org/abs/2306.04797) also uses Pauli expansions. No novelty claim is made for the coordinate transformation.

## Matched measurements

[Paired data](build.csv) compare a baseline rebuilt from the same checkout with the old per-moment constructor against the shared implementation. The baseline computes the same partition, forms each physical parity product with a set, and calls ResponsePlan::new on the original gates. Both use the same probability transforms, seed and lookup sampler. Timings are medians of nine fresh process pairs in alternating order. Build includes the ideal plan and the physical error map. Total includes sampler preparation and drawing shots at 1% readout flips. Excluded costs are parsing, startup, output formatting and a final diagnostic partition check. RSS is the peak of the whole worker from wait4. The encoded 128-wire case draws 65,536 shots. All other cases draw 1,024. Compare construction times across widths and total times within a row.

| Circuit | Wires | Rescan build | Shared build | Build ratio | Total before / after |
|---|---:|---:|---:|---:|---:|
| Encoded pairs | 8 | 0.0476 ms | 0.0348 ms | 1.37× | 0.091 / 0.083 ms |
| Encoded pairs | 32 | 0.384 ms | 0.101 ms | 3.80× | 0.535 / 0.257 ms |
| Encoded pairs | 64 | 2.404 ms | 0.216 ms | 11.14× | 2.701 / 0.510 ms |
| Encoded pairs | 128 | 17.070 ms | 0.585 ms | 29.16× | 41.527 / 25.642 ms |
| Encoded pairs with bridge | 128 | 17.961 ms | 0.669 ms | 26.86× | 18.542 / 1.251 ms |
| Rank 256, one reading | 256 | 0.0737 ms | 0.0668 ms | 1.10× | 0.093 / 0.088 ms |
| Rank 256, four readings | 256 | 0.361 ms | 0.175 ms | 2.07× | 0.399 / 0.214 ms |
| 1,000 interleaved Clifford gates | 12 | 0.366 ms | 0.103 ms | 3.54× | 0.410 / 0.151 ms |
| 48 tied noncommuting pulses | 2 | 0.952 ms | 0.958 ms | 0.99× | 0.984 / 0.992 ms |

For the 128-wire case with 65,536 shots, total time improves by 1.62× and median peak RSS changes from 3.94 to 3.98 MiB. Sampling now dominates. For the two-wire tied circuit, construction is essentially unchanged, with a small measured slowdown. The expensive contraction remains. The rank-256 controls use single-wire X rotations and one or four overlapping long output parities, exercising many independent directions with little local reduction. The ratios are descriptive for these fixtures and this machine. The optimization changes both frame construction and physical parity bookkeeping, so the table does not isolate their individual contributions.

Across nine performance fixtures and 15 smaller fixtures with three readout rates, 61,632 factor probabilities were bit-identical to the rescan implementation. The benchmark compares all packed words of 1,024 shots per performance fixture in each of scalar and lookup modes, and checks equal seeded digests for the timed shots. The full [mixed circuit](mixed.csv), [ladder](ladder.csv), [wide noise](wide_noise.csv), [scalar noise](check_0.csv) and [lookup noise](check_1048576.csv) checks reproduced their saved CSVs byte for byte. All encoded physical and logical Qulacs checks passed again. A native and WebAssembly regression compares four overlapping parity rows, including a dependent row, in a 131-wire circuit against separate ResponsePlan constructions. It exercises phase changes, tied rotations and noisy XOR attenuation.

## Reproduce

Use the worker from the [reference setup](../reference/README.md#reproduce). The rescan builder copies the core crate into a temporary directory and replaces only the joint table constructor, leaving the checkout unchanged. PY selects the build environment, and QPY selects the Qulacs environment.

```sh
"$PY" "$p/build_rescan.py" "$d/rescan"
"$QPY" "$p/joint_build.py" "$d/rescan/worker" "$d/worker"
```
