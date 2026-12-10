# Stepping through the published Sycamore circuit

Open **File → Load Template → Scale experiments → Sycamore random sampling (53 qubits)**. The 20-cycle circuit has 81 editor steps and 3,263 gates, including 430 calibrated two-wire gates. Each wire readout shows the probability of measuring 1 on that wire.

| Editor step | Wire probabilities available at the default 1 MiB workspace limit | Column marker |
|---|---|---|
| 0 | All 53 wires start at zero | None |
| 1–14 | 53 of 53 | None |
| 15–42 | 1–33 of 53, depending on the step | Amber `*` |
| 43–81 | 0 of 53 | Red `?` |

The last available probability is at step 42. **Run** reaches step 81 and reports all 53 marginals as unavailable. This walkthrough supplies individual wire probabilities wherever their calculation fits. Generating a full-register joint sample requires a separate computation. [Published circuit and depth sweep](README.md)

On 2026-12-09 a native release test selected every step in order, checked the corresponding column marker, and called Run. The 82 selections took 227 ms in one run, excluding template loading and drawing. All 998 displayed probabilities after gates matched the independent double-precision Cirq reference within 3.85 × 10⁻⁶ absolute error. The initial 53 probabilities also matched zero. The reference replays the calibrated source gates in each output wire’s backward cone, up to 16 input wires. [Editor regression](../../../crates/quantsim_ui/src/handlers/menu_bar_handler/sycamore_sampling_tests.rs) · [Reference generator](depth_reference.py)

```sh
cargo test --release --locked -p quantsim_ui --lib sycamore_sampling_preserves -- --nocapture
```

The template was also compared gate by gate against the SHA-256-pinned published seed-0 circuit. All 3,263 gates on the 53 mapped wires agreed across the 81 moments, with zero maximum difference between the complex128 gate-matrix entries decoded from the two source files. To repeat the check, run `python edited_prefix_reference.py --check-template SOURCE.py` in this directory. [Reference checker](edited_prefix_reference.py)

## Sampling after the last gate

The separate bond-32 strip-MPS benchmark evolved all 20 cycles and generated one million 53-bit draws from its approximate state. The 2026-12-09 rerun took 92.1 s including startup and read-back, with 341.2 MiB peak process RSS. With the benchmark seed the entire output file matched the previous replay by SHA-256. Across all 53 wires the largest absolute difference between a sampled frequency and its generating state's probability was 0.001144. The ideal unrestricted XEB of these draws is unknown. [Sampler and reproduction](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/strip_moving.md#unrestricted-draws) · [Independent hardware-output comparison](https://github.com/benschneider/quantum_algorithm_simulator/blob/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks/sycamore-sampling/factor_conversion.md#independent-hardware-output-check)

## Exact readout beyond the editor cutoff

A separate Rust core query can recover q27 after steps 43–46. It chooses a time to split the circuit, evolves the small independent components before the split and sums the possible states of the wires that the later gates depend on. The sum retains every branch. At step 43 the unsplit backward cone contains 20 wires. Splitting after step 10 leaves nine wires to evolve in the second part.

| Query | Probability of 1 | Estimated numerical workspace | Native planning + execution |
|---|---:|---:|---:|
| q27 after step 43 | 0.4967420812 | 80.4 KiB | 15.6 ms |
| q27 after step 46 | 0.5005054440 | 81.1 KiB | 16.2 ms |
| q27 after step 43, one exchange angle increased by 0.19 rad | 0.4976695761 | 80.4 KiB | 15.6 ms |

All six controls, including the edited circuit with the wire labels permuted, agreed with the independent references to within 3 × 10⁻¹⁰. Times are single release measurements. The workspace is a planner estimate for numerical buffers, including compiled gates; total process RSS was not measured for the Rust kernel. At the final step this planner declined q52 under 1 MiB and a limit of 100 million estimated amplitude visits. The public editor still uses the walkthrough described above. [Rust regression](../../../crates/quantsim_core/tests/temporal_marginal_edits.rs) · [Independent tensor contractions](observable_contraction.md)
