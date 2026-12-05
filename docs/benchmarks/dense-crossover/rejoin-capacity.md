# Rejoining factors within a retained buffer

The [ordered prefix comparison](tensor-prefix.md) measures the subsequent improvement to tensor products in fresh and retained storage. For replay from the later source, first apply its baseline patch in a separate copy.

December 5, 2026. The [transfer comparison](tensor-transfer.md) left a 64 MiB allocation holding 32 MiB of amplitudes after a budget-limited split at 22 wires. The following CX required 64 MiB of output. The previous solver asked for a fresh buffer while counting the retained allocation as live, and rejected the gate. Reusing the allocation now permits the same exact evolution within the original limit. [Admission and bookkeeping](../../../crates/quantsim_core/src/core/grouped.rs) · [Expansion and tests](../../../crates/quantsim_core/src/core/grouped/rejoin.rs)

## Admission

| Condition | Outcome |
|---|---|
| No explicit limit or fresh output fits beside live inputs | Keep the existing fresh allocation |
| Fresh output exceeds the limit and a participating factor has enough capacity | Expand that input in place |
| No participating factor has enough capacity | Return the original error at the authored gate |
| Requested width is unaddressable | Reject without changing any input |

The fresh path takes priority to preserve the existing allocation and release behavior on previously admitted runs. A retained vector can be larger than the output, so its entire capacity stays charged to the budget. Wire metadata is reserved before moving the vector. Only the other retired inputs reduce the live count. The operation uses no additional heap buffer for amplitudes. The cap applies to grouped dense amplitude buffers during evolution. Inline states, metadata, the worker pool and readout require additional memory. Reuse requires one participating allocation large enough for the complete output. Separate smaller allocations cannot be combined.

For two trees of 11 wires, the first join needs 64 MiB plus 64 KiB of live inputs. One byte less still fails at this join. With a budget of 67,174,400 bytes the previous build completed the first split in place but failed at the next gate, step 24 in the zero-based CX fixture. At a 96 MiB budget it could allocate a fresh 32 MiB remainder and rejoin, while 96 MiB minus one byte failed. The new build succeeds at 64.0625 MiB, the smallest limit that admits the first join. The comparison checked both boundaries with the one-leaf cases at each tested width. Two-leaf cases can have different intermediate allocation sizes.

## Safe expansion

If the retained input has L amplitudes and s bits belong to lower inputs, output index i uses retained address (i >> s) & (L−1). Order the sources by the original factor order. For a remaining output prefix of length E, every required source address is below S = min(L, 1 + ((E−1) >> s)). Fill the suffix [S,E) from the untouched prefix [0,S). The two slices are disjoint and each output depends only on the prefix and other immutable factors. Continue with E = S. When S = E, the source address equals its destination throughout the prefix. This happens with s = 0 or at length one. The final prefix can be updated entry by entry. Large disjoint suffixes use the existing native parallel threshold. WebAssembly stays sequential.

The algorithm preserves the initial complex multiplication by one and the order of every subsequent product. It also preserves wire order, append order, normalization, and the exact split and sampling rules. It requires O(N) writes for N output amplitudes and O(kN) products for k factors. The vector is resized within its existing capacity before filling. No unsafe code or scratch amplitude vector is required.

## Runtime and peak memory

The [fixture](rejoin_capacity.rs) builds the two trees, releases a leaf and adds the indicated number of CX or CZ gates. The three-factor fixture releases two leaves, prepares each with H, and adds Toffoli gates. Odd counts leave the factors joined, even counts release them again. Each cell gives median grouped evolution in milliseconds / maximum process peak RSS in MiB across five fresh processes. Apple M1 Max, release builds, alternating order. Timings include joins and splits, excluding circuit construction and export. The previous build rejected every tight case. Its unrestricted result provides a numerical and runtime reference. The current unrestricted column isolates variation in the existing path. [All samples](rejoin-capacity.csv)

| Wires | Extra gates | Workers | Previous unrestricted | Current unrestricted | Current tight |
|---:|---|---:|---:|---:|---:|
| 12 | 8 × CX | 1 | 0.116 / 2.3 | 0.114 / 2.3 | 0.119 / 2.3 |
| 12 | 8 × CX | 4 | 0.116 / 2.3 | 0.117 / 2.3 | 0.118 / 2.3 |
| 12 | 8 × Toffoli | 1 | 0.168 / 2.4 | 0.167 / 2.3 | 0.195 / 2.3 |
| 12 | 8 × Toffoli | 4 | 0.169 / 2.4 | 0.167 / 2.3 | 0.197 / 2.3 |
| 18 | 8 × CX | 1 | 5.503 / 8.5 | 5.634 / 8.5 | 6.074 / 6.5 |
| 18 | 8 × CX | 4 | 4.117 / 10.8 | 4.170 / 10.8 | 4.595 / 6.7 |
| 18 | 8 × Toffoli | 1 | 8.723 / 9.5 | 8.778 / 9.5 | 10.560 / 6.5 |
| 18 | 8 × Toffoli | 4 | 7.125 / 12.8 | 7.102 / 12.8 | 8.946 / 6.7 |
| 22 | 1 × CX | 1 | 33.195 / 98.6 | 33.501 / 98.6 | 31.681 / 66.5 |
| 22 | 1 × CX | 4 | 20.616 / 99.0 | 20.095 / 99.0 | 15.925 / 67.0 |
| 22 | 8 × CX | 1 | 95.792 / 98.6 | 96.471 / 98.6 | 103.031 / 66.5 |
| 22 | 8 × CX | 4 | 54.287 / 99.0 | 54.264 / 99.0 | 50.687 / 67.0 |
| 22 | 8 × CZ | 1 | 63.052 / 98.5 | 62.998 / 98.5 | 71.181 / 66.5 |
| 22 | 8 × CZ | 4 | 62.830 / 99.0 | 61.330 / 99.0 | 58.057 / 67.0 |
| 22 | 8 × Toffoli | 1 | 148.780 / 114.6 | 148.681 / 114.6 | 174.664 / 66.6 |
| 22 | 8 × Toffoli | 4 | 101.097 / 115.1 | 101.137 / 115.0 | 79.759 / 67.0 |

At 22 wires, four-worker reuse reduced peak RSS by 32 MiB for CX and CZ and 48 MiB for Toffoli compared with unrestricted execution. The 22-wire, eight-Toffoli case was faster at four workers, and slower at one worker. The 18-wire case can be slower even at four workers. These results support treating reuse as a way to honor a budget. There is no new default for unrestricted execution. Alternate implementations using a backward scalar loop, a fixed stride and pair-wise expansion gave no consistent advantage across widths and worker counts.

## Correctness and replay

Both native builds agreed byte for byte on unrestricted outputs. The candidate with the tight limit produced those same bytes, including all 19,972,096 complex amplitudes and 7,168 seeded shots across 28 cases at each worker count. The WebAssembly builds passed the same comparison in Node, including the expected failure sites. Across platforms all component values and shot sequences agreed exactly. In four CZ cases, 6,642 amplitudes had different signs of zero across platforms, already present in the baselines. [Per-case checks](rejoin-platforms.csv)

All 368 native release core tests passed. The new tests check pointer and capacity identity, bookkeeping with a separate live factor, unaddressable or insufficient capacity, and exact ordered products including signed zeros and subnormals with the retained input in each position. Parallel tests use two and three inputs. The ordinary mixed controls reproduced the previous full exports on 57 circuits with one and four native workers. The H₂ sweep reproduced all 371,712 trial amplitudes and 18 energies using one, five and nine geometry workers. Clippy reported the existing 18 warnings.

Apply the [baseline patch](rejoin-baseline.patch) in a separate copy of the measured tree. It unlinks the new module and restores the previous admission logic. Run the following commands in each checkout, setting the output folder to /tmp/rejoin-after in the candidate. The native driver requires Python 3.11 or later with wait4. The optional last argument to the Node driver checks exact numerical values and shots across targets and counts sign differences at zero.

```sh
bench=docs/benchmarks/dense-crossover
out=/tmp/rejoin-before
mkdir -p "$out"
PYTHONPATH=docs/benchmarks/mixed-boundary python3 -c 'import sys; from run import build, Path; build(Path(sys.argv[1]),Path(sys.argv[2]))' "$out" "$bench/rejoin_capacity.rs"
core=crates/quantsim_core
target=wasm32-unknown-unknown
lib="$core/target/$target/release"
cargo build --manifest-path "$core/Cargo.toml" --target-dir "$core/target" --target "$target" --lib --release --locked --offline
rustc --edition=2021 --crate-type cdylib --target "$target" "$bench/wasm_rejoin.rs" -o "$out/worker.wasm" -C opt-level=3 -L dependency="$lib/deps" -L dependency="$core/target/release/deps" --extern quantsim_core="$lib/libquantsim_core.rlib"
# After both builds
python3 "$bench/compare_rejoin.py" /tmp/rejoin-before/worker /tmp/rejoin-after/worker
node "$bench/compare_rejoin_web.cjs" /tmp/rejoin-before/worker.wasm /tmp/rejoin-after/worker.wasm /tmp/rejoin-after/worker
```
