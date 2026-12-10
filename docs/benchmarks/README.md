# Simulator verification

The [solver guide](solver-selection.md) explains which circuit and readout properties determine execution. Its Rust examples run in CI alongside checks that exercise the automatic selector on edited circuits.

The [0.4.6 amplitude experiment](cyclotomic/phase-counting.md#native-batched-amplitude-lookup) covers graph circuits with forbidden and allowed outputs, a ladder, and calibrated Sycamore controls. It records runtime, resident memory and comparison with independent amplitudes.

Historical trial files, reference generators and reports are available in the [research checkpoint](https://github.com/benschneider/quantum_algorithm_simulator/tree/3d0310e8de397280a0a52de7dd646d1603847596/docs/benchmarks).
