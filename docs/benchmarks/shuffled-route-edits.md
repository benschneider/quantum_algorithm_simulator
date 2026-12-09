# Mixed paths after gate and wire edits

The public compact planner and its executable plan were tested on straight paths, randomly relabeled paths, and the same paths closed into rings. Every wire starts with a local Rx or Ry rotation. Two layers of directed CX and CRz gates connect neighboring logical wires, followed by a local H. Two wires have explicit input preparations. The shuffle uses seed 4321.

| Wires | Circuit edit | Straight planning / evolution (ms) | Shuffled planning / evolution (ms) |
|---:|---|---:|---:|
| 40 | Original mixed path | 0.007 / 0.035 | 0.038 / 0.048 |
| 40 | CX replaced by fSim | 0.006 / 0.037 | 0.037 / 0.050 |
| 40 | Closing CZ edge | 0.051 / 0.228 | 0.041 / 0.224 |
| 512 | Original mixed path | 0.071 / 0.442 | 0.594 / 0.439 |
| 512 | CX replaced by fSim | 0.073 / 0.441 | 0.581 / 0.442 |
| 512 | Closing CZ edge | 0.687 / 3.290 | 0.648 / 3.279 |

At checkpoint `8f54284`, the public planner selected Grouped for every shuffled path and every ring at 13, 40 and 512 wires. Its straight open paths selected PairedSite. The comparison at 40 and 512 wires checked the old planning decision only.

Each entry is the median of seven release runs for that phase. All twelve cases selected and executed the paired-site MPS. Timing starts after circuit construction and ends after evolution, before readout. These short timings depend on the machine and its load.

For each straight and shuffled 13-wire case, all 8,192 complex amplitudes and 13 wire probabilities were compared to dense evolution, including a control reversal and the closing edge. The maximum allowed differences were 7 × 10⁻⁷ for amplitudes and 2 × 10⁻⁶ for marginals. Adding a single CZ to a shuffled path with a five-neighbor hub gave it a sixth neighbor. The plan switched from paired-site MPS to grouped and passed the same amplitude check. At 40 and 512 wires, a second circuit with a single Ry preparation, directed fanout and asymmetric terminal X gates has two analytic physical output addresses. Both amplitudes matched to 2 × 10⁻⁷. For each layout, all 256 seeded draws belonged to the analytic support and replayed identically.

Run the controls and timing probe from the repository root:

```sh
cargo test --manifest-path crates/quantsim_core/Cargo.toml --locked --release --test shuffled_route_edits
cargo test --manifest-path crates/quantsim_core/Cargo.toml --locked --release --test shuffled_route_edits -- --ignored --nocapture
```
