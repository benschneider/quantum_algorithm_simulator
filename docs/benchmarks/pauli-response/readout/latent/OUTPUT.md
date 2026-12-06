# Combine small output distributions once for repeated shots

5 December 2026 · experimental Quantsim core on a451a74 plus local changes · macOS arm64

The [partial measurement compiler](LOCAL.md) builds local tables cheaply. Combining many local draws on every shot can dominate runtime. ParitySampler::output_table computes the distribution of their XOR in independent coordinates of the requested outputs. It includes the affine offset and physical readout noise. ParitySampler::with_output_lookup uses this distribution for one alias draw per shot if it fits, falling back to the existing grouped lookup otherwise. This is opt-in. The existing scalar and grouped methods retain their seeded sequences. A successful combined lookup has its own sequence.

## Measured cost

The [matched sweep](output_bench.csv) uses the 128-wire hidden-pair circuit, 320 dense Pauli rotations, 1% independent physical flips, 1 MiB lookup payload and a convolution allowance of 2²⁶ source and destination combinations. Seven fresh processes per case with alternating method order. Total includes planning, preparation and 65,536 shots with a digest. Peak RSS includes the diagnostic partition. The crossover column is the first tested count where median preparation plus sampling is lower, on the grid 64, 256, 1,024, 4,096, 16,384 and 65,536. It is a coarse measurement for this circuit and machine. Higher ranks and the repeated-row control use only 65,536 shots.

| Requested bits | Rank | Total grouped → combined | Peak RSS grouped → combined | First winning shot count |
|---:|---:|---:|---:|---:|
| 8 | 8 | 16.60 → 1.53 ms | 4.06 → 3.92 MiB | 64 |
| 10 | 10 | 18.00 → 1.66 ms | 4.06 → 3.92 MiB | 256 |
| 13 | 13 | 17.40 → 2.52 ms | 4.08 → 4.12 MiB | 4,096 |
| 15 | 15 | 17.31 → 5.43 ms | 4.08 → 5.00 MiB | 16,384 |
| 16 | 16 | 17.34 → 17.33 ms | 4.09 → 4.06 MiB | fallback |
| 127 | 127 | 27.85 → 27.96 ms | 4.33 → 4.33 MiB | fallback |
| 128 repeated | 10 | 18.18 → 1.93 ms | 4.12 → 3.97 MiB | single count |

For ten outputs preparation takes 0.211 ms and drawing 65,536 shots takes 0.905 ms. Prior grouped times are 0.174 ms and 17.27 ms. For 15 outputs preparation rises to 3.99 ms and the combined lookup payload is 576 KiB. Rank 16 would require 1,152 KiB and exceeds the allowance. Both fallback cases preserve the grouped digest. Repeated requests use the same physical noise and stay in a rank-ten span even with 128 outputs. The current API leaves the choice of shot count to the caller.

## Construction and checks

Binary elimination on the factor and noise masks gives a basis of their output span. Each source outcome has an address in this basis. Starting at zero, convolve one factor at a time, adding nonnegative products into bins whose addresses are the XOR of the two contributing addresses. The table grows as independent directions appear. Each physical flip pattern mixes pairs of bins. The affine offset is applied at readout. The table permits point probability queries and assigns zero outside its affine span. Its entries are binary64, with the same initial CDF rounding as the scalar sampler. Tiny probabilities can lose relative precision. The maximum is 65,536 states. Work charges the existing table size times each source table size before convolution. The byte allowance for lookup bounds retained payload, excluding scratch and allocation overhead. Wide alias tables use 16-bit indices and 48–53 coin bits. The legacy tables retain 8-bit indices and the original coin.

The [48 checks](output_check.csv) compare every combined probability with logical Qulacs factors on 16 and 128 wires and full physical Qulacs distributions at 16 wires. They include a bridge, overlapping parities, affine shifts and flip rates 0, 0.01, 0.5 and 0.97. Maximum absolute error is 9.66 × 10⁻¹⁵ and maximum total variation is 1.44 × 10⁻¹⁴. All sampled histograms at 65,536 shots fit conservative per-bin Bernstein bands. Tests reconstruct alias probabilities through 65,536 states, enumerate shared flips, check exact budget boundaries, and exercise packed outputs across 130 bits. No automatic dispatch change.

Use the [worker build](../reference/README.md#reproduce) and environment from the [uniform study](UNIFORM.md#reproduce).

```sh
"$QPY" "$p/latent_output.py" "$d/worker" check
"$QPY" "$p/latent_output.py" "$d/worker" bench
```

The [purification pilot](PURIFICATION.md) uses the joint probability table to evaluate observables conditioned on success.
