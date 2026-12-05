# Recognizing paired transitions in a gate matrix

The first experiment handled a single changing bit. The [extension to simultaneous flips](#pairs-with-several-changing-bits) describes the recognition rule. The [division on load comparison](matrix-division.md) measures the subsequent execution change.

## Single changing bit

A matrix may connect many pairs of local basis states while leaving the same set of bits fixed in every transition. For every nonzero entry Mᵣ꜀, compute r XOR c. The bitwise OR of these differences identifies all bits that can change. If this mask has a single bit, fixing the others divides the matrix into independent 2 × 2 blocks. A diagonal matrix permits any choice of bit. The grouped solver now uses this check for built-in registry matrices after the existing gate shortcuts. General matrices changing several bits go through the full row calculation. User-supplied custom matrices remain outside the grouped solver's supported inputs. [Implementation and tests](../../../crates/quantsim_core/src/core/grouped/matrix_pairs.rs)

The unchanged bits select a block, which can differ for every control pattern. Each contiguous run with the same selector applies that block to pairs of amplitudes in place. The selected coefficients are converted to f64 once per gate. Each output sums the two products in ascending column order, starting from positive zero. With finite inputs the omitted terms are signed zeros. They leave the original sum unchanged, including its zero sign. An identity block adds positive zero to each entry. The existing ordered norm routine finishes the gate and the split check is unchanged. The largest block table has four entries for an eight-row matrix. The existing pair traversal and tile storage are reused. No additional state vector is allocated.

The comparison with zero is exact. A test adds the smallest positive f32 on a second changing bit and verifies that the pair routine declines before mutating the factor. Other tests compare every output component and the squared norm with the full dot product for one, two and three operands in scrambled physical order, including signed zeros, subnormals, identity blocks and distinct complex blocks. The 18-wire test uses a four-thread pool with operands spanning the tile boundary.

## Native measurements

Three circuit families share the [same runner](small_factors.rs) and start with a Ry/CX chain. The matrix fixture then applies 150 seeded XPow, YPow, CXPow and CYPow gates. The coupled fixture mixes SYC, MOVE, CCNOT, CY, √X, √Y, √Z and Ry, exercising both the new routine and full matrix fallback. The boundary fixture uses H, Rx, Ry, Rz, CX, CZ and SWAP, which already had their own updates. All tables compare the preceding [normalization change](ordered-mass.md#across-the-native-width-boundary) with the same build plus the matrix recognizer. [Raw timings](matrix-pairs-native.csv)

Medians of complete grouped evolution on an Apple M1 Max over three seeds (53, 197, 311) and four alternating runs. The native timer excludes circuit construction and export. A separate verification run exported every complex amplitude and 256 seeded shots per circuit. SHA-256 matched across both builds and all worker counts for each family. Across 42 circuits this covers 5,929,008 amplitudes and 10,752 shots per configuration.

| Fixture | Wires | 1 thread before / after (ms) | 2 threads before / after (ms) | 4 threads before / after (ms) |
|---|---:|---:|---:|---:|
| matrix | 10 | 0.634 / 0.423 | 0.633 / 0.409 | 0.636 / 0.411 |
| matrix | 12 | 2.216 / 1.296 | 2.230 / 1.288 | 2.217 / 1.290 |
| matrix | 15 | 16.891 / 9.325 | 17.127 / 9.243 | 16.902 / 9.326 |
| matrix | 16 | 33.563 / 17.228 | 33.031 / 12.874 | 36.612 / 16.493 |
| coupled | 4 | 0.035 / 0.035 | 0.035 / 0.036 | 0.035 / 0.035 |
| coupled | 10 | 0.634 / 0.499 | 0.634 / 0.500 | 0.634 / 0.498 |
| coupled | 16 | 34.071 / 24.055 | 33.987 / 21.461 | 38.514 / 24.727 |
| coupled | 18 | 132.162 / 90.891 | 127.921 / 77.338 | 153.919 / 75.221 |
| boundary | 12 | 0.717 / 0.717 | 0.716 / 0.717 | 0.721 / 0.722 |
| boundary | 15 | 5.176 / 5.160 | 5.148 / 5.133 | 5.129 / 5.135 |
| boundary | 16 | 8.225 / 8.254 | 7.566 / 7.725 | 11.286 / 11.404 |
| boundary | 17 | 15.977 / 15.976 | 14.696 / 14.744 | 18.221 / 18.333 |
| boundary | 18 | 31.574 / 31.523 | 25.752 / 25.735 | 20.724 / 21.135 |
| boundary | 20 | 125.298 / 123.501 | 99.731 / 99.204 | 65.338 / 65.675 |

## WebAssembly

Node 22.16.0, sequential release modules. Timing includes circuit construction, evolution, full export and 256 shots. Medians across three seeds and four alternating rounds after two warmups, with 50, 8 and 1 executions per observation at 8, 12 and 16 wires respectively. All 126 checked prefixes gave identical binary outputs (63 boundary, 36 matrix, 27 coupled). [Samples](matrix-pairs-wasm.csv)

| Fixture | 8 wires before / after (ms) | 12 wires before / after (ms) | 16 wires before / after (ms) |
|---|---:|---:|---:|
| boundary | 0.171 / 0.170 | 1.471 / 1.470 | 22.181 / 22.078 |
| matrix | 0.346 / 0.240 | 3.966 / 2.345 | 60.754 / 34.250 |
| coupled | 0.336 / 0.263 | 3.934 / 2.721 | 60.619 / 41.516 |

Both molecular bases retain all 371,712 trial amplitudes by digest and all 18 final energies at 1, 4 and 9 workers. They use the existing Ry/CX updates. This is a regression check.

For replay, build the [mixed runner](small-factors.md) with each core version. Pass a binary output filename and the family name `matrix`, `coupled` or `boundary`. Compare the files before appending `time-only` to the arguments for timing. Set `RAYON_NUM_THREADS` to 1, 2 or 4 before launching each process. The baseline omits the call to `apply_matrix_pairs` and uses the original operand mapping in `apply_matrix_entries`. The [molecular driver](../chemistry-readout/trial-sweep.md#verification-and-replay) verifies the stored digests and energies.

The [paired driver](compare_factors.py) automates the native export checks and four timing rounds using Python 3.11 or newer. Pass paths to two runners built from the same fixture source against the respective libraries. It writes a combined CSV to standard output and the three verified digests to standard error.

```sh
python3 docs/benchmarks/dense-crossover/compare_factors.py /tmp/before/worker /tmp/after/worker > /tmp/matrix-pairs.csv
```

## Pairs with several changing bits

For each nonzero entry outside the diagonal, compare the input and output addresses by XOR. When every difference is the same nonzero mask d, each basis state r can couple only to itself or r XOR d. Applying the same mask twice restores r, so the pairs are disjoint. This covers exchange of 01 and 10 in MOVE and Sycamore (d = 11 in binary), as well as controlled rotations and all the earlier single-bit patterns. Different nonzero masks still invoke the full matrix update. Diagonal matrices permit any pairing. The criterion uses exact zeros and applies to built-in registry matrices with up to three operands. No circuit-specific recognition or approximation is involved.

The solver maps d to the physical bits of the factor. Its highest set bit separates each pair into a lower and upper half. The remaining mask permutes aligned runs within the upper half. A worker receives a span large enough to contain every lower flip. Normalization tiles keep their original addresses and ordered fold. Some very wide spans limit parallelism, particularly when both high bits flip. The table contains up to four 2 × 2 blocks, with separate arithmetic for identity, diagonal, exchange and full blocks. Applying the two terms in reverse order produces the same binary sum for finite inputs because addition is commutative and the original accumulator starts at +0. All previous normalization and split criteria are retained. The implementation uses the existing state and normalization buffers.

Tests exercise all seven nonzero masks across three operands in permuted wire order and compare both components of every amplitude and the total norm with the original full rows. The top-bit tests span the traversal grains used with two and four workers. A distinct second mask with the smallest nonzero f32 coefficient is rejected before state mutation.

### Native exchange sweep

The exchange family starts with the same Ry/CX chain and applies 150 seeded gates, choosing SYC about half the time, MOVE and Rx about one quarter each. The other three families are unchanged. Baseline is the one-bit implementation above. Medians over three seeds and four paired repetitions on the M1 Max, measuring evolution with compilation, construction and export outside the timer. All 57 circuits reproduced 10,073,136 complex amplitudes and 14,592 seeded shots by SHA-256 across the two builds and three worker counts. [Raw samples](exchange-native.csv) · [Paired runner](compare_factors.py)

| Fixture | Wires | 1 thread before / after (ms) | 2 threads before / after (ms) | 4 threads before / after (ms) |
|---|---:|---:|---:|---:|
| exchange | 10 | 0.757 / 0.364 | 0.749 / 0.359 | 0.749 / 0.358 |
| exchange | 12 | 2.773 / 1.170 | 2.757 / 1.171 | 2.759 / 1.174 |
| exchange | 16 | 41.534 / 14.743 | 40.986 / 12.009 | 44.689 / 15.157 |
| exchange | 18 | 161.724 / 53.943 | 155.849 / 38.259 | 173.719 / 26.019 |
| exchange | 20 | 645.122 / 211.740 | 623.519 / 150.578 | 650.104 / 90.539 |
| coupled | 4 | 0.036 / 0.033 | 0.035 / 0.034 | 0.035 / 0.033 |
| coupled | 10 | 0.498 / 0.365 | 0.499 / 0.365 | 0.498 / 0.366 |
| coupled | 16 | 24.085 / 14.860 | 21.380 / 11.834 | 24.485 / 14.944 |
| coupled | 18 | 90.916 / 54.172 | 77.285 / 38.343 | 74.557 / 26.324 |
| matrix | 16 | 16.860 / 17.520 | 12.781 / 12.885 | 16.588 / 16.390 |
| boundary | 16 | 8.218 / 8.291 | 7.545 / 7.724 | 11.678 / 11.636 |
| boundary | 20 | 123.792 / 123.994 | 99.398 / 100.145 | 65.164 / 64.063 |

At 20 wires the exchange family improved by 3.05× with one worker and 7.18× with four workers. A preliminary version updated whole slabs and ran normalization separately, taking about 193 ms with four workers at that width. The final version keeps exchange partners together while retaining the existing normalization tile predictions. The one-bit matrix control at 16 wires rose by 3.9% on one worker. The ordinary mixed control at 20 wires changed little. The benefit depends on the transitions in the workload.

Peak RSS for the whole native exchange family, with export disabled, was 39.13 MiB for both builds at four workers. At one worker the larger of two runs was 42.78 MiB before and 38.94 MiB after, with individual measurements overlapping near 39 MiB. These are process high-water marks from macOS wait4, including all widths and seeds in the process. The samples support similar memory use. [Memory samples](exchange-rss.csv)

### WebAssembly exchange sweep

Sequential release in Node 22.16.0, measuring the entire fixture including construction, export and sampling with the protocol above. Binary outputs matched across 189 prefixes including the newly timed widths. [Samples](exchange-browser.csv)

| Fixture | 8 wires before / after (ms) | 12 wires before / after (ms) | 16 wires before / after (ms) |
|---|---:|---:|---:|
| exchange | 0.345 / 0.250 | 4.045 / 2.283 | 63.217 / 33.826 |
| coupled | 0.261 / 0.232 | 2.772 / 2.149 | 41.764 / 31.179 |
| matrix | 0.240 / 0.252 | 2.344 / 2.397 | 34.735 / 35.546 |
| boundary | 0.171 / 0.171 | 1.503 / 1.498 | 22.428 / 22.448 |

Both H₂ bases retain all 371,712 complex trial amplitudes by digest and all 18 energies at 1, 4 and 9 workers. The exchange path does not apply to their Ry/CX gates.

The native command above now includes the exchange fixture by default. For WebAssembly, build the same [adapter](wasm_factors.rs) with each core using the two commands below, once per version. Use distinct output module filenames. Then pass both paths to the [Node comparison](compare_factors_web.cjs). The adapter shares the native gate generator and returns the bytes of each prefix's amplitudes and shots.

```sh
core=crates/quantsim_core
bench=docs/benchmarks/dense-crossover
target="$PWD/$core/target"
lib="$target/wasm32-unknown-unknown/release"
cargo build --manifest-path "$core/Cargo.toml" --target-dir "$target" --target wasm32-unknown-unknown --lib --release --locked
rustc --edition=2021 --crate-type cdylib --target wasm32-unknown-unknown "$bench/wasm_factors.rs" -o /tmp/after.wasm -C opt-level=3 -L dependency="$lib/deps" -L dependency="$target/release/deps" --extern quantsim_core="$lib/libquantsim_core.rlib"
node "$bench/compare_factors_web.cjs" /tmp/before.wasm /tmp/after.wasm > /tmp/exchange-web.csv
```
