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

### Where the 4,096 × 4,096 matrix decode spends time and memory

Eight alternating pairs of fresh release processes decoded the same 12-qubit `mix4` row-form fixture at `441d9ae`. Production took 598.7 ms (range 586.8–628.8 ms) with 871.8 MiB peak RSS. The earlier five-trial result for the decode portion of the first run was 509.1 ms. This rerun reproduced the memory peak. The stage-instrumented build took 597.3 ms with 871.9 MiB peak RSS. File reading and gate execution are outside both decode timers.

| Stage | Median time (ms) | Live malloc after (MiB) | Resident after (MiB) |
|---|---:|---:|---:|
| Enter matrix decoder with JSON string in memory | — | 32.4 | 34.4 |
| Buffer the matrix as Serde content | 223.2 | 546.5 | 550.9 |
| Try the saved column-major layout | 0.019 | 546.5 | 551.0 |
| Deserialize the buffered content into typed rows | 143.5 | 738.6 | 743.8 |
| Release the Serde content | 26.9 | 224.5 | 743.8 |
| Build the column-major matrix and release the rows | 199.7 | 160.4 | 871.8 |

The JSON is 32.4 MiB on disk. Serde's untagged layout detector buffers every coefficient, including the zeros. On this build each content slot occupies 32 bytes, so 16,777,216 slots alone account for 512 MiB. The measured live allocation grew by 514.1 MiB during buffering. Typed row entries use 12 bytes each and added another 192.1 MiB while that buffer was live. The saved-layout attempt rejected the first row in about 19 microseconds.

Releasing the content freed 514.1 MiB of live allocations. RSS at that boundary held at 743.8 MiB. The final step consumes rows while writing to the column-major matrix, with a 32 KiB stride between consecutive columns of one row. At the end, RSS had reached 871.8 MiB while live malloc was down to 160.4 MiB, consistent with the 32.4 MiB input and the 128 MiB complex32 matrix. The stage time includes coefficient conversion, matrix writes and row destruction. The next candidate is a streaming decoder that accepts both JSON layouts and avoids the full content buffer and typed row copy.

The diagnostic patch exposes the pinned Serde 1.0.226 untagged decoder's content-buffer and variant attempts, retaining the original per-coefficient derive and matrix constructor. Each stage timer stops before sampling the macOS allocator and Mach task statistics. The outer timer also covers the rest of the circuit JSON, circuit construction, probes and trace output. Medians are computed independently. Both builds subsequently produced bit-identical output for all 8,192 amplitudes. [Stage samples](decode-stages.csv) · [Production and profiled process totals](decode-totals.csv)

To replay on macOS, build the release probe at `441d9ae`, keep a copy of the binary, apply the [diagnostic patch](decoder-stages.patch) to a separate checkout of that commit and build the probe again. Generate the fixture with `sparse_gate_load generate gate.json 12 mix4` (SHA-256 `f9af87d4ee9ecd4eb054522810cc43678d35300cf8cd0cccf8a703ceb459d2af`). Run the [profile driver](profile-decoder.py) from the repository root:

```sh
python3 docs/benchmarks/sparse-custom-gates/profile-decoder.py /path/to/production/sparse_gate_load /path/to/profiled/sparse_gate_load gate.json
```

### Streaming the two matrix JSON layouts

The decoder appends coefficients to the buffer that backs the final matrix as it reads JSON. The saved layout supplies column-major data followed by dimensions and can use the buffer immediately. For editable rows, the decoder validates each row width and reorders the buffer in place. Square matrices use a tiled transpose. Rectangular matrices use one visited bit per coefficient for permutation cycles.

| 4,096 × 4,096 gate | JSON size | Previous decode | Streaming decode | Speedup | Peak process RSS, previous → streaming |
|---|---:|---:|---:|---:|---:|
| Editable rows | 32.4 MiB | 585.1 ms | 236.4 ms | 2.47× | 871.9 → 164.7 MiB |
| Saved column-major | 160.2 MiB | 2,081.3 ms | 562.4 ms | 3.70× | 2,863.7 → 292.7 MiB |

Both files contain the same 12-qubit `mix4` gate and initial state. The saved layout encodes every zero as a complex pair. Each figure is a median over eight fresh native release processes per build and layout on an Apple M1 Max, with alternating order. Timing starts with the file already read into a string and includes decoding and loading the circuit. Peak RSS includes the string and the resulting 128 MiB matrix. Gate execution and writing the output were separate correctness runs.

Every one of the 8,192 output complex32 amplitudes matched byte for byte across both builds and both layouts, including the archived result from the direct sparse-row benchmark. The compatibility suite covers square and rectangular matrices, empty shapes, malformed inputs, and floating-point edge cases. [Streaming decoder](../../../crates/quantsim_core/src/core/types/matrix_json.rs) · [Compatibility tests](../../../crates/quantsim_core/tests/matrix_json.rs) · [Raw timing and memory samples](streaming-trials.csv)

For replay, build the updated `sparse_gate_load` example against the previous decoder at `3d0cccb` and the streaming decoder. Copy the updated example into the baseline checkout for its `resave` command. The [driver](compare-decoders.py) generates the editable fixture, writes the saved fixture with the normal circuit serializer, times both, and compares all four amplitude outputs.

```sh
python3 docs/benchmarks/sparse-custom-gates/compare-decoders.py /path/to/previous/sparse_gate_load /path/to/streaming/sparse_gate_load
```

### Sparse JSON on the same 4,096 × 4,096 gate

The editor can export custom gates as little-endian compressed sparse rows (CSR). The JSON contains the dimensions, row offsets, column indices and complex values. The 12-qubit `mix4` matrix has four nonzeros in each row, so the sparse file stores 16,384 coefficients for 16,777,216 possible positions. The file sizes below include the whole circuit and its initial state.

| Circuit JSON layout | File size (bytes) | Decode time (ms) | Peak process RSS (MiB) |
|---|---:|---:|---:|
| Editable rows | 33,928,761 | 204.71 | 164.80 |
| Saved column-major | 168,007,267 | 478.71 | 292.64 |
| Sparse CSR | 498,291 | 1.21 | 3.31 |

These are medians of 12 fresh native release processes per layout on an Apple M1 Max. Each of the six possible layout orders ran twice with the same executable. Decode timing starts after reading the uncompressed JSON file into a string and includes circuit construction. Peak RSS includes the string and decoded circuit. In separate first runs, all 8,192 complex32 amplitudes matched byte for byte across the three layouts and against the archived dense-layout result. [Raw trials](layout-trials.csv)

In the JSON editor, refreshing from the circuit compacts eligible custom matrices when their CSR indices, offsets and values take less storage than the dense coefficients. This is an in-memory size estimate and serialized size varies with the values. Rust callers can request the same export with `CircuitData::compact_custom_gate_matrices()` before serialization. Imported CSR matrices stay sparse through gate preparation. Existing editable row and saved column-major JSON files continue to load.

To replay, build the release `sparse_gate_load` example and pass it to the [three-layout driver](compare-layouts.py):

```sh
cargo build --offline --locked --release --manifest-path crates/quantsim_core/Cargo.toml --example sparse_gate_load
python3 docs/benchmarks/sparse-custom-gates/compare-layouts.py crates/quantsim_core/target/release/examples/sparse_gate_load
```
