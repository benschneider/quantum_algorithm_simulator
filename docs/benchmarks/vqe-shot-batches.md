# Sampling the Ising VQE energy

The exact optimizer contracts its observables directly. This separate experiment measures the same Hamiltonian from shots at three fixed angles. The circuit uses the existing three-layer Ry/Rz/CZ ansatz with public gate parameters stored as f32. Its continuously varying rotations fall outside the [parity-coordinate prototype](entropy-budget/parity-basis.md).

For each angle, the probe measures all adjacent ZZ terms from the same computational-basis shots. A second circuit appends Hadamards on every wire to measure all X terms together. Each basis uses eight independently seeded batches of 256 shots. At 64 qubits the probe prepares one sampler per state and basis and reuses it across the eight batches. Changing the angle or basis prepares a fresh state.

| Qubits | Automatic backend in both bases | Shots across three angles | Largest exact basis-energy difference | Largest sampled energy error, in standard errors |
| ---: | --- | ---: | ---: | ---: |
| 8 | Grouped | 12,288 | 9.53 × 10⁻⁸ | 2.55 |
| 64 | Paired-site MPS | 12,288 | 4.17 × 10⁻⁷ | 1.87 |

For the deterministic check, the probe enumerates all 256 probabilities at eight qubits and contracts diagonal observables at 64. It compares each basis contribution separately with the f64 full-chain MPS reference. For the shot check, each draw contributes the sum of its basis’s terms. The reported standard error therefore includes covariance between terms measured on the same shot. The two bases use disjoint seeds. These six comparisons cover sampled energies at fixed parameters. The exact optimization loop and its gradient checks are separate measurements. [Results by angle](vqe-shot-batches.csv) · [Exact VQE benchmark](vqe-window-cones.md)

Reproduce from the repository root on the December 3, 2026 checkout.

```sh
cargo run --release --locked --offline --manifest-path crates/quantsim_core/Cargo.toml --example vqe_energy_probe -- shot-batches
```
