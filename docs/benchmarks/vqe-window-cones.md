# Per-layer causal cones in the exact Ising VQE loop

On December 3, 2026, the automatic 64-wire solve went from **2.538 to 1.775 ms**. The example optimizes one shared angle over three layers of nonuniform local rotations and nearest-neighbor CZ gates. Its energy-and-gradient request selects seven-wire windows, two at a time. The eight-wire case has only two windows and took about 72 µs on both builds. [Window implementation](../../crates/quantsim_core/examples/vqe_energy_probe/windows.rs)

| Wires | Baseline (ms) | Per-layer cones (ms) | Pairs faster | Objective calls | Accepted updates | Final energy |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0.07273 | 0.07198 | 21/32 | 8 | 6 | −0.155539299524115 |
| 64 | 2.53802 | 1.77492 | 32/32 | 14 | 11 | −27.552076903868446 |

The last CZ layer maps an interior X observable to Z–X–Z and leaves each neighboring ZZ observable unchanged. Walking toward the input, single-wire rotations preserve support and a commuting CZ layer expands it by at most one neighbor per side. An interior window therefore needs rotations on seven, five and three wires in circuit order. The solver computes the union of the observable supports across both lanes once per batch. It skips the same gates in forward evolution, reverse evolution and the tied-angle gradient. The eight-wire batch joins the two boundary windows, so its union still spans all seven wires at every layer.

The exact objective contracts complex amplitudes and differentiates the energy directly. Its general angle-dependent rotations do not fit the benchmark parity index's complete Hadamard sandwich with Boolean signs. A computational-basis CDF also discards the relative phase needed for X expectations. The solver only uses the narrower cones for the energy-and-gradient request. An explicit final-state request still uses the full MPS. [Request routing](../../crates/quantsim_core/examples/vqe_energy_probe/plan.rs)

## Measurements

An isolated source snapshot at `c61d834` supplied both builds. Only the window kernel differed. Each pair ran in two fresh release processes, alternating which build ran first, with one Rayon worker on native arm64 macOS. Each process ran the eight-wire solve followed by the 64-wire solve. Times include plan construction, line search and convergence. The 64-wire interquartile ranges were 2.536–2.572 ms and 1.772–1.783 ms. The eight-wire intervals overlapped. [All 128 timing records](vqe-window-cones-trials.csv)

Separate instrumented binaries accumulated time inside each objective call. Values below are medians of 12 process totals per build for all 14 calls in the 64-wire solve. The stage timers themselves add overhead. The end-to-end table uses uninstrumented executables. [Stage totals in nanoseconds](vqe-window-cones-stages.csv)

| 64-wire stage | Baseline (ms) | Per-layer cones (ms) |
|---|---:|---:|
| Forward rotations, copies and CZ | 0.789 | 0.530 |
| Reverse rotations and CZ | 0.728 | 0.474 |
| Tied-angle contractions after layer one | 0.679 | 0.382 |
| First-layer product, derivative and CZ | 0.257 | 0.273 |
| Hamiltonian application and energy | 0.107 | 0.110 |
| First-layer adjoint contraction and CZ | 0.078 | 0.080 |
| Gate construction | 0.035 | 0.035 |
| Packing windows | 0.031 | 0.031 |

## Verification

At each accepted angle, a fresh full-chain MPS evaluated the energy. Shifting each individual rotation by +π/2 and −π/2 and summing the resulting partial derivatives gave an independent tied-angle gradient. The largest absolute discrepancies are below. The dense regression also checks energies and finite-difference derivatives at 7, 8, 9 and 12 wires in both serial and two-window modes. [Per-angle evidence](vqe-window-cones-shifts.csv)

| Wires | Angles | Shifted MPS preparations | Max energy difference | Max gradient difference |
|---:|---:|---:|---:|---:|
| 8 | 7 | 336 | 5.11 × 10⁻¹⁵ | 2.09 × 10⁻¹⁴ |
| 64 | 12 | 4,608 | 1.76 × 10⁻¹² | 1.78 × 10⁻¹² |

All seven eight-wire angles, energies and gradients matched the recorded baseline trace at printed precision. Across the 12 accepted 64-wire angles, the largest change in θ was 1.01 × 10⁻¹². The converged θ differed by 3.6 × 10⁻¹⁵. The local rotations on the unused wires can affect the intermediate seven-wire state, so agreement with the independent full circuit is checked at the observable and gradient level. [Baseline trace](vqe-first-layer-shifts.csv)

For a timing replay, build the solver at `c61d834` and at the candidate in separate checkouts with the same toolchain. Run `auto` in alternating order, once per process, and take the median for each width. Run the verification outside the timing loop.

```sh
core=crates/quantsim_core/Cargo.toml
cargo build --release --locked --offline --manifest-path "$core" --example vqe_energy_probe --target-dir target
RAYON_NUM_THREADS=1 target/release/examples/vqe_energy_probe auto
RAYON_NUM_THREADS=1 target/release/examples/vqe_energy_probe check-window-shifts
cargo test --release --locked --offline --manifest-path "$core" --example vqe_energy_probe --target-dir target
```
