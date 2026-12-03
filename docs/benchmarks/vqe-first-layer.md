# First-layer product derivative in the VQE window solver

On December 3, 2026, the automatic 64-wire optimization loop went from 2.959 to 2.543 ms (14.1% less time). The circuit has three layers of tied-angle single-wire rotations and nearest-neighbor CZ gates. The measured path is the exact seven-wire window objective in the VQE example. It computes the Ising energy and its gradient deterministically.

| Wires | Before (ms) | Product derivative (ms) | Time saved | Accepted updates | Final energy | Final gradient |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0.07790 | 0.07121 | 8.6% | 6 | −0.1555392995241149 | 7.051454105 × 10⁻⁷ |
| 64 | 2.95927 | 2.54344 | 14.1% | 11 | −27.5520769038684676 | −7.4206106 × 10⁻⁹ |

Before the first CZ layer, each rotated wire is independent. For a prefix state *a* and the next rotated wire *v*, the solver forms *a* ⊗ *v* and its tied-angle derivative using the product rule. Each added wire doubles the initialized prefix. One reusable buffer holds twice the derivative so the reverse pass can contract it directly with the adjoint. The subsequent entangling layers use the original window evolution. Parameter updates recompute all angle-dependent values, and the same buffer is overwritten on each window. The batched solver adds 4,096 bytes of tangent storage. The width, observable set and convergence criteria are unchanged. [Window kernel](../../crates/quantsim_core/examples/vqe_energy_probe/windows.rs)

## Measurement and verification

Each reported time is the median of 26 fresh native release processes per build, alternating which executable ran first in each pair. In each process `vqe_energy_probe auto` times plan construction and the full solver loop at eight wires, then 64 wires, with one Rayon worker. Both builds made 8 and 14 objective calls respectively. Before and after final energies differed by at most 7.11 × 10⁻¹⁵ and final gradients by at most 5.65 × 10⁻¹⁴. These timings exercise the energy-and-gradient request. [104 per-width timing records](vqe-first-layer-trials.csv)

At each of the 19 accepted angles, a fresh full-chain MPS evaluated the unshifted energy and independently computed the tied gradient by shifting every rotation occurrence by ±π/2. Across seven eight-wire angles and 12 sixty-four-wire angles, the check used 336 and 4,608 shifted MPS preparations respectively. The largest absolute energy difference was 1.63 × 10⁻¹². The largest absolute gradient difference was 2.04 × 10⁻¹². These checks run outside the timer. [Same-angle energy and gradient comparisons](vqe-first-layer-shifts.csv)

To replay from the repository root, run the following commands. To reproduce the comparison, build the same example at baseline commit `0605f94` in a separate checkout, then alternate its `auto` invocation with the candidate.

```sh
core=crates/quantsim_core/Cargo.toml
cargo build --release --locked --offline --manifest-path "$core" --example vqe_energy_probe --target-dir target
RAYON_NUM_THREADS=1 target/release/examples/vqe_energy_probe auto
RAYON_NUM_THREADS=1 target/release/examples/vqe_energy_probe check-window-shifts
cargo test --release --locked --offline --manifest-path "$core" --example vqe_energy_probe --target-dir target
```
