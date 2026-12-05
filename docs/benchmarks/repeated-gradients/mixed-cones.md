# Automatic observable cones on mixed circuits

Each public `MpsReversePlan::evaluate` call returns the normalized energy and one derivative for every authored Ry gate. The benchmark builds the same native worker against commit `576f334` and the current checkout. The current plan reports its chosen route in a separate untimed process. All cases use one worker and the same binary64 gate specifications, Hamiltonian weights, layout and parameter vectors in both builds.

## Measurements

Each pair shows the previous and current implementation, in that order. Times are per energy and full gradient vector.

| Circuit | Current route | Reused plan (ms) | First plan + evaluation (ms) | Reused peak RSS (MiB) |
|---|---|---:|---:|---:|
| 512-wire mixed brickwork, seed 83 | Observable cones | 89.16 → 1.495 | 90.74 → 2.331 | 21.55 → 4.30 |
| 512-wire mixed brickwork, seed 197 | Observable cones | 90.63 → 1.445 | 92.64 → 2.287 | 21.34 → 4.28 |
| 512-wire shuffled gate order, seed 311 | Observable cones | 81.17 → 1.380 | 83.14 → 2.237 | 19.36 → 4.23 |
| 512-wire Ising, all angles active | Observable cones | 21.48 → 6.266 | 23.08 → 7.900 | 22.80 → 6.16 |
| 512-wire Ising, one active wire | Active wires | 0.056 → 0.051 | 0.758 → 0.790 | 4.25 → 4.36 |
| 12-wire mixed brickwork, ten rounds | Canonical MPS | 25.45 → 25.37 | 26.50 → 26.56 | 4.86 → 4.88 |
| 8-wire shuffled gate order, three rounds | Observable cones | 0.060 → 0.020 | 0.114 → 0.074 | 2.44 → 2.22 |

On the three wide mixed circuits, the reused plan took 59–63× less time and reduced peak RSS by 15–17 MiB. Every two-wire gate still joins physical neighbors after the gate-order shuffle. This comparison measures the benefit of bounded observable support in connected, shallow circuits. The ten-round control kept the canonical MPS route as its support expanded.

Across twelve parameter vectors, both implementations were checked against twelve reference energies and all 9,504 derivatives. On the three wide mixed circuits alone, the maximum absolute error across 6,144 derivatives fell from 2.56 × 10⁻¹² to 9.52 × 10⁻¹⁶. The largest energy error fell from 1.36 × 10⁻¹² to 1.50 × 10⁻¹⁵. Both controls retaining their previous route returned bit-identical energies and gradients. [Per-vector errors and routes](mixed-cone-accuracy.csv)

The earlier 43-point, 512-wire active-angle sweep also passed across 66,048 gradient components. Its largest absolute gradient error was 2.03 × 10⁻¹⁵ overall and 1.02 × 10⁻¹⁵ on the points routed to observable cones. All 76 earlier eight- and sixteen-wire reference vectors passed their existing thresholds.

## Circuits and reference

The 512-wire brickwork circuits have two rounds. Each round applies one independent Ry and one seeded choice of H, S or a continuous phase per wire in either order, followed by a matching of nearest-neighbor CX or CZ gates. The second round shifts the matching by one physical wire. Each CX has a randomized control direction. The shuffled circuit starts with the same gate-generation procedure and shuffles all 2,559 gates into one temporal order. Width, gate count and maximum interaction distance stay fixed. Logical wire labels are randomly permuted over the physical chain. The energy sums 512 random one-wire and 256 random two-wire Pauli terms, including Y, plus a constant. Two parameter vectors per circuit change the angles and the positions of the exact zero rotations. All 1,024 derivative slots are retained in both vectors.

The 12-wire, ten-round circuit exercises an expanding cone. A shuffled eight-wire circuit supplies a full-register control. Two 512-wire Ising controls use the three-layer circuit from the previous window experiment, with either three nonzero angles on the middle wire or all 1,536 angles nonzero.

The independent reference uses 60-decimal-digit arithmetic. It evolves full-state vectors for the eight- and twelve-wire mixed circuits. At 512 wires it evolves dense states on each term's backwards causal support. Production and reference therefore share the wide locality premise; for five reduced eight-wire mixed fixtures a full-state adjoint and independent parameter shifts check the local reference. For the wide Ising controls the earlier dense-window reference is reused. [Reference implementation](mixed_gradient_reference.py) · [Circuit generator](mixed_circuits.py)

Times are medians of five fresh processes per version and mode, alternating execution order across trials. Reused-plan timing starts after one complete warm-up and averages the calls at two parameter vectors for each mixed circuit. First-call timing includes construction of the public plan, route discovery and one complete evaluation on the first vector. Both clocks exclude fixture decoding, fixed gate matrix construction, worker startup and output formatting. Peak RSS is the largest whole-process measurement among the five trials for that mode.

## Replay

From the repository root, with Python 3.12+, NumPy, mpmath and the locked Cargo dependencies available locally:

```sh
python3 docs/benchmarks/repeated-gradients/mixed_gradient_bench.py /tmp/qs-mixed-gradients
```

[Raw timing and RSS trials](mixed-cone-trials.csv) · [Per-vector routes and errors, including RMS](mixed-cone-accuracy.csv)
