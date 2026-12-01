# Loading dense-authored sparse custom gates

The editor reads a custom gate as a dense big-endian matrix. The first simulation run converts it to compressed sparse rows (CSR) in little-endian wire order. The baseline at `da6c660` allocated a second dense matrix to reverse the row and column indices. The direct builder counts nonzeros per row, allocates the CSR arrays once, and visits the source columns in bit-reversed order to fill sorted column indices. Both passes read contiguous coefficients within each source column.

### Isolated conversion

Medians of five fresh release processes per build and fixture. Each cell shows baseline → direct. Conversion starts with the same dense matrix in memory. Peak RSS is the process high-water mark, including the input.

| Matrix dimensions | Nonzeros per row | Conversion (ms) | Peak RSS (MiB) |
|---|---:|---:|---:|
| 1,024 × 1,024 | 1 | 9.37 → 2.02 | 18.2 → 10.1 |
| 1,024 × 1,024 | 4 | 9.56 → 2.04 | 18.3 → 10.2 |
| 2,048 × 2,048 | 1 | 69.83 → 8.49 | 66.3 → 34.2 |
| 2,048 × 2,048 | 4 | 73.70 → 8.83 | 66.5 → 34.3 |
| 4,096 × 4,096 | 1 | 304.53 → 33.80 | 258.4 → 130.3 |
| 4,096 × 4,096 | 4 | 344.02 → 33.45 | 258.7 → 130.5 |

### Circuit JSON and first run

The load timer starts with the file already read into a string. It covers JSON deserialization, loading the circuit, and the first public `Circuit::run`, including preparation, gate application and readout. Output writes are outside the timer. The combined time is the median of the per-trial sums. The fixtures use the editable JSON row format, with real zeros and complex nonzero coefficients.

| Gate qubits | Nonzeros per row | Decode + first run (ms) | Peak RSS (MiB) |
|---:|---:|---:|---:|
| 10 | 1 | 36.9 → 29.9 | 74.1 → 66.1 |
| 10 | 4 | 38.3 → 30.8 | 74.5 → 66.5 |
| 11 | 1 | 199.0 → 127.8 | 287.4 → 255.4 |
| 11 | 4 | 195.5 → 130.1 | 288.3 → 256.2 |
| 12 | 1 | 832.2 → 564.2 | 1,126.8 → 998.8 |
| 12 | 4 | 864.0 → 558.9 | 1,128.4 → 1,000.4 |

On the largest four-entry fixture the updated path spent 509.1 ms decoding and loading the authored circuit, then 49.6 ms in its first run. A separate process stopping immediately after decode peaked at 871.8 MiB on both builds. The editable input spells out all 16,777,216 coefficients. The public run also clones authored operations before preparing them. [Matrix deserializer](../../../crates/quantsim_core/src/core/types.rs) · [Circuit preparation](../../../crates/quantsim_core/src/core/circuit.rs)

### Correctness and replay

The one-entry fixture is a phased permutation. The four-entry fixture permutes rows and columns of four-point Fourier blocks. Both use reordered target wires, one spectator wire and a normalized complex input across all basis states. Every CSR row offset, column index and complex coefficient matched byte for byte. Every final complex32 amplitude also matched byte for byte, covering 28,672 amplitudes across the six distinct fixtures.

Measurements used an Apple M1 Max with 32 GB RAM, macOS 27.2.1 and Rust 1.99.1. The runner alternates build order and collects each child's peak RSS with `wait4`. Build the same [probe](../../../crates/quantsim_core/examples/sparse_gate_load.rs) in a checkout of `da6c660` and in the updated checkout, copying the probe into the baseline's examples directory. In each checkout run:

```sh
cargo build --release --locked --manifest-path crates/quantsim_core/Cargo.toml --example sparse_gate_load
```

Pass the two resulting executables to the [runner](run.py):

```sh
python3 docs/benchmarks/sparse-custom-gates/run.py /path/to/baseline/sparse_gate_load /path/to/direct/sparse_gate_load
```

The runner writes fixtures, comparison outputs and timings under `target/sparse-gate-load/results`. [Raw trial data, including decode-only controls](trials.csv)
