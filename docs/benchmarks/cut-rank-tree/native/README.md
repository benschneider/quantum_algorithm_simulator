# Recovering exact graph-phase amplitudes after a wire permutation

Measured 2026-12-03 on Apple M1 Max. The native graph-phase planner now retries an expensive wire order on its existing graph. If a cut exceeds its ten-bit rank cap, it groups connected components of the remaining graph, or connected components of its complement, and prices the resulting linear sweep. Between graph components there are no edges. Between complement components every possible edge is present, so only the parity of the selected bits crosses their boundary. Unsplit portions retain physical wire order. The usual physical-order path runs first. The same rank cap, batch-work bound, substitution of fixed output bits, and exact eighth-root coefficients apply to either order. [Native solver](../../../../crates/quantsim_core/src/core/compact/cut_rank.rs)

The shuffled fixtures start from alternating complete joins and disjoint unions with a connected root. Each wire independently receives one of the four odd powers of T. We measured four output strings, including zero and all ones. Partial measurement fixes every fourth logical wire in the computational basis. The two seeds independently vary the wire permutation, phases, and two requested outputs. Times below are medians of six calls per row and revision. Peak RSS covers the entire fresh worker. The process guard rejects allocations whose projected RSS would exceed 256 MiB. Stopped processes had approximately 132 MiB resident at rejection. [Raw trials](trials.csv)

| Graph | Wires | Final H | Before ms | After ms | After peak MiB |
|---|---:|---:|---:|---:|---:|
| Logical order | 64 | 64 | 0.188 | 0.193 | 3.12 |
| Shuffled | 64 | 64 | Guard | 0.190 | 3.11 |
| Shuffled | 64 | 48 | Guard | 0.178 | 3.12 |
| Logical order | 128 | 128 | 0.912 | 0.927 | 4.02 |
| Shuffled | 128 | 128 | Guard | 0.949 | 4.02 |
| Shuffled | 128 | 96 | Guard | 0.503 | 3.99 |
| Dense rank-four bipartite | 128 | 128 | 1.801 | 1.792 | 3.42 |
| Independent pairs | 128 | 128 | 0.204 | 0.203 | 2.81 |
| Random | 128 | 128 | Guard | Guard | 131.94 at stop |

The old build completed 12 of 24 distinct fixtures. The new build completed 20. Both stopped on all four random controls. Every previously completed output was byte-identical. Independent exact references use a two-parity recurrence on the original logical join/union tree, a Walsh factorization for the rank-four graph, and direct factorization of disjoint pairs. Each integer numerator is converted using 140-digit decimal arithmetic. The largest relative difference on nonzero native cut-rank outputs was 2.04 × 10⁻¹⁶. The independent-pairs compact path had a maximum of 2.37 × 10⁻¹⁴. The partial checks include global and local phases from fixed nonzero bits. [Fixtures and oracle](run.py)

At the native route's current limit of 128 wires, this order is sufficient to recover every shuffled hierarchical fixture in the sweep using the existing arithmetic. The binary-tree research probe measures a separate regime through 1,024 wires. [Binary contraction](../README.md)

## Replay

Build the guarded worker once on each source snapshot, then run the comparison on macOS. Both workers used Rust 1.99.1, release optimization, one native worker, and the quadratic stabilizer index feature. The sources were the working tree at base 18104c6 immediately before and after adding the order retry. To reproduce a no-retry control from the new source, use a disposable copy and replace its retry on a declined authored order with an immediate decline.

```sh
python3 docs/benchmarks/cut-rank-tree/native/run.py --build /tmp/order-before
python3 docs/benchmarks/cut-rank-tree/native/run.py --build /tmp/order-after
python3 docs/benchmarks/cut-rank-tree/native/run.py --before /tmp/order-before/worker --after /tmp/order-after/worker --output /tmp/order-trials.csv
```

SHA-256 worker identities were `217fe1b1eb25c01c87c3cf45d14cf8f73e0d6f7b361c42ad7a31de0f175f890e` before and `c0c27f0d47995a5845283cc5a5a6d127a9d9f27b360ef77dabda44b015e53e06` after.
