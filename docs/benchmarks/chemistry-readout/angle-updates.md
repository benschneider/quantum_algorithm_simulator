# Rebinding conditional Ry rotations

These measurements isolate the transform. [Sharing ordered sums](ordered-tiles.md) covers the subsequent optimization for layers with many ambiguous angles and includes the latest H₂ worker measurements.

December 4, 2026. A layer with N conditional angles needs N physical rotations. Each physical rotation is a signed average of all the branch angles, with signs given by one Walsh row. The reusable plan stores the gate locations in Walsh row order and uses the same butterfly traversal as the phase table. It accepts a transformed value when both ends of its error interval round to the same f32 bits. If any of four consecutive rows is ambiguous, it recomputes all four sums in their original order, sharing the sign from their common upper bits. Layers shorter than 32 branches use direct sums. Each update runs in O(N log N) when every coefficient is certified, with an O(N²) worst case. The scratch allocation is 16 bytes per branch of the largest layer, reused across updates (8 KiB at 10 qubits, 32 KiB at 12 and 512 KiB at 16). [Plan and rounding tests](../../../crates/quantsim_core/src/ry_preparation.rs)

## Binding time

Median milliseconds per update on a single native worker (macOS arm64). Four paired runs alternate build order. The timer covers parameter validation and writing the new angles into the existing circuit. The random fixture uses deterministic signed values in [−2.85, 2.85]. The sparse fixture keeps one in 71 entries. The repeated fixture cycles through four decimal values and creates severe cancellation. The wide-range fixture scales by powers of two from −110 to +109. The builds produced identical bytes for all 349,416 physical f32 angles across 24 fixtures. [Fixture](angle_updates.rs) · [Samples](angle-updates.csv)

| Qubits | Random before / after (ms) | Sparse before / after (ms) | Repeated before / after (ms) | Wide range before / after (ms) |
|---:|---:|---:|---:|---:|
| 6 | 0.001092 / 0.0002472 | 0.001093 / 0.0001772 | 0.001093 / 0.0004114 | 0.001093 / 0.0002474 |
| 8 | 0.0148 / 0.001327 | 0.01478 / 0.001275 | 0.01483 / 0.005393 | 0.01458 / 0.001332 |
| 10 | 0.2906 / 0.00715 | 0.2907 / 0.006615 | 0.2905 / 0.08492 | 0.2906 / 0.006679 |
| 12 | 5.176 / 0.07095 | 5.174 / 0.0322 | 5.178 / 1.371 | 5.176 / 0.03195 |
| 14 | 83.55 / 0.5619 | 83.57 / 0.1405 | 83.52 / 21.59 | 83.54 / 0.2261 |
| 16 | 1335 / 16.98 | 1335 / 0.8536 | 1337 / 338.7 | 1338 / 6.417 |

A release WebAssembly module executed the 24 angle fixtures in Node 22.16.0. The 349,416 stored angles matched the scalar native baseline byte for byte.

## H₂ stretch

Nine geometries per basis. Both builds include the grouped pair updates and pivot search. These are averages of two matched runs in opposite orders, with startup included in the full sweep. Synthesis includes Python branch calculation and native binding, summed over workers. Peak RSS is the larger sampled process-tree sum, measured every 10 ms. The SHA-256 checks covered all 371,712 complex amplitudes across 141 trials. All 18 final energies matched the previous results exactly. [Driver and checks](trial-sweep.md) · [Samples](angle-updates-h2.csv)

| Orbitals | Workers | Synthesis before / after (s) | Sweep before / after (s) | Peak before / after (MiB) |
|---:|---:|---:|---:|---:|
| 28 | 1 | 0.026 / 0.006 | 0.904 / 1.015 | 137 / 137 |
| 28 | 4 | 0.029 / 0.008 | 0.646 / 0.637 | 485 / 487 |
| 28 | 9 | 0.036 / 0.010 | 0.622 / 0.611 | 1059 / 1055 |
| 60 | 1 | 0.399 / 0.018 | 5.809 / 5.440 | 481 / 480 |
| 60 | 4 | 0.421 / 0.020 | 2.356 / 2.254 | 1850 / 1850 |
| 60 | 9 | 0.485 / 0.026 | 1.509 / 1.427 | 4129 / 4125 |

At 28 orbitals with one worker, synthesis time fell by 20 ms while the mean full sweep took 111 ms longer. Worker startup varied between the two runs. The raw measurements include separate timings with the workers already loaded.

## Rounding bound

For one Walsh row let S be its exact real sum, Q its original ordered f64 sum, W its f64 butterfly result, and P the maximum magnitude of an exact prefix. Write L for the exact sum of absolute inputs and M for its computed f64 sum. Let m count nonzero inputs, h = log₂ N, u = 2⁻⁵³ and γₖ = ku/(1−ku). The bound is used for mu ≤ 1/8. Zero additions preserve the running numeric value. All inputs have magnitude at most f32::MAX, keeping both sums finite. With round-to-nearest, f64 additions whose exact result is subnormal are exact because the inputs are integral multiples of the subnormal unit.

1. At an ordered addition, the new absolute error is at most (1+u) times the old error plus u times the magnitude of the new exact prefix. Iterating gives |Q−S| ≤ ((1+u)ᵐ−1)P ≤ γₘP. Each leaf in the butterfly tree has at most h rounding factors, so |W−S| ≤ γₕL, and L ≤ M/(1−γₘ).
2. The auxiliary value B starts at the absolute leaf value. A butterfly records max(B_left, |W_left| + B_right) for both signs. Each prefix is a disjoint union of complete left subtrees and a final leaf. The sum of the magnitudes of their computed totals is bounded by B/(1−u)ʰ, allowing for rounding in the auxiliary additions. Their combined error is bounded by γₕL because the subtrees are disjoint. Thus P ≤ B/(1−u)ʰ + γₕL.
3. Combining these bounds gives |Q−W| ≤ γₘ B/(1−u)ʰ + (1+γₘ)γₕ M/(1−γₘ). With mu ≤ 1/8 and h below the machine word width, the two coefficients are below 3mu and 3hu respectively. The implementation allows 4u(mB+hM), with a floor of the smallest normal f64 on the mass term to cover underflow. Rounding the interval endpoints to f64 is monotone and Q is representable. Dividing both by N and casting to f32 are monotone too. Matching endpoint bits therefore certify the original stored value. A sign change across zero or an f32 midpoint invokes the ordered calculation. All-zero layers return the original positive zero.

## Replay

Build the runner from the repository root with the pinned Cargo dependencies. It prints per-update times and writes the stored angles in physical gate order. The scalar reference formula is in the core rounding test. Compare the binary files from both builds with `cmp`. For the H₂ sweep use the cached trial driver with 1, 4 and 9 workers. [H₂ commands](trial-sweep.md)

```sh
mkdir -p /tmp/angle-run
PYTHONPATH=docs/benchmarks/mixed-boundary python3 -c 'from run import build, Path; build(Path("/tmp/angle-run"), Path("docs/benchmarks/chemistry-readout/angle_updates.rs"))'
/tmp/angle-run/worker /tmp/angle-run/angles.bin
```
