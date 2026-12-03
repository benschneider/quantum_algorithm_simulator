# Scaled amplitude readout on shared-control cycles

On December 3, 2026, we replayed four widths from the [external-engine comparison](cycle-engine-comparison.md). The automatic grouped phase solver recovered all 192 occupied probes that rounded to zero across the three widest tested circuits and their two wire orders. The circuits use the archived mask 0, probe seed 1841, shot seed 42 and the same natural and shuffled wire orders. [Capacity worker](src/bin/tree_capacity.rs)

| Active wires | Occupied probes recovered¹ | Exact zero probes¹ | Range of log₂ probability on occupied probes | Natural, ordinary / scaled (ms)² | Shuffled, ordinary / scaled (ms)² |
|---:|---:|---:|---:|---:|---:|
| 2,000 | 32 representable | 32 | −1,528 to −1,465 | 1.04 / 1.04 | 0.80 / 0.79 |
| 4,096 | 32 underflowed | 32 | −3,110 to −3,033 | 1.64 / 1.63 | 1.61 / 1.62 |
| 8,192 | 32 underflowed | 32 | −6,209 to −6,086 | 3.27 / 3.29 | 3.26 / 3.31 |
| 32,768 | 32 underflowed | 32 | −24,682 to −24,389 | 14.74 / 14.74 | 14.76 / 14.77 |

¹ Counts are per wire order. For each occupied probe the reference derives the integer squared-magnitude exponent and one of eight phases directly from the signed circuit. The binary exponent and log₂ probability matched exactly, and the complex mantissa agreed within two binary64 epsilons. All forbidden probes returned zero with log₂ probability of negative infinity. The legacy output stream of 512 complex amplitudes and 2,048 ordered full-width shots matched the previous worker byte for byte. The reference also independently replayed the random draws for every shot.

² Median elapsed time for 64 address lookups across three fresh single-worker release processes on an Apple M1 Max. Each ordinary call immediately precedes the scaled call on the same address. The timing excludes circuit preparation, reference calculations and sampling. This warm comparison measures the cost of the extra exponent on this workload.

## Reproduction

```sh
bench=docs/benchmarks/entropy-budget
cargo build --release --locked --manifest-path "$bench/Cargo.toml" --bin tree_capacity --target-dir target
unzip -o "$bench/cycle-engine-masks.zip" -d target/scaled-cycle-masks
for n in 2000 4096 8192 32768; do
  for order in natural shuffled; do
    RAYON_NUM_THREADS=1 target/release/tree_capacity "$n" "$order" \
      target/scaled-cycle-masks/mask-0.bin --family shared --check-scaled
  done
done
```

Each `scaled` record gives lookup nanoseconds, occupied probes, forbidden probes and the minimum and maximum values of −log₂ probability among occupied probes. The existing `TREE_CAPACITY_EVIDENCE` setting writes ordinary real/imaginary binary64 values followed by the packed sampled addresses for bytewise comparison. The frozen baseline executable had SHA-256 `71a5aae408228697d0e74d3a1fffc8fcb8d093a5afb216b9a8c7bd1884989af0`.
