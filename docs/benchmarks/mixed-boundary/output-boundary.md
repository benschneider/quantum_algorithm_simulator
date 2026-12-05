# Tracing requested output bits through independent gates

December 5, 2026. The [previous block search](../dense-crossover/order-search.md#fresh-mixed-circuits) chose compact evolution on shuffled seed 701. The planner found 38 of 96 attempted trees within its structural limits. The least expensive scored 4.28 times the compact estimate. Splitting controlled gates into rank-three tensors at both operands increased that ratio to 12.35 in a pilot. A separate search over 7,680 variations of merge priorities on the original graph reached 2.09. These were exploratory measurements on the motivating fixture.

The [follow-up on search cost](search-budget.md) measures a larger retry when the original planning allowance has room. Use the [patch sequence](block-history.md) to restore this experiment from the current checkout.

## Changing the network

For a gate G with one finite nonzero entry in each row, a requested output r satisfies ⟨r|G = G[r,c]⟨c| for its unique column c. Substitute c for r and multiply the requested amplitude by the complex coefficient. This preserves its phase. A row with a second nonzero entry requires a sum and closes the affected wires to further substitutions. Testing the stored matrix uses exact zeros. A nonzero rotation as small as the smallest positive f32 closes the wire. No magnitude threshold or truncation is involved. The selection is algebraically exact for the block gate matrices, with the usual floating-point rounding in the product and contraction.

The [backward scan](../../../crates/quantsim_core/src/core/compact/blocks/network/boundary.rs) crosses a retained operation only on disjoint wires. Earlier interactions with a closed wire close all operands, preserving dependencies. Requested addresses and complex factors are transformed in reverse gate order. The remaining network is compiled in forward order. On seed 701 the scan extracts seven CNOTs and nineteen Rz rotations across independent wires, despite an H in the last column. The network shrinks from 95 to 88 leaves. Against the original budget the standard priorities still score 1.009 times the cutoff. The additional priority favors a smaller output relative to the larger input, including a penalty for the number of varying output bits. The best admissible reduced plan in twelve attempts wins. The two changes work together on this fixture.

The [selector](../../../crates/quantsim_core/src/core/compact/blocks.rs) runs the original search first. A successful plan is returned unchanged. A search failing entirely on structural limits retains its existing fallback and negative record. Only a completed search that loses on cost can trigger the backward scan. It requires a removed two-wire interaction and a strictly smaller compiled network. At most 1,024 operations and 4,096 query addresses are transformed. The old network is released before building the new one. The retry searches twelve additional orders with the same rank-20, 32 MiB cache and 64 MiB live tensor limits. The first search can try up to 96 orders. The retry never reads or writes its structural failure record. The original compact estimate is the cutoff for contraction cost. That estimate excludes the extra scan and planning time. An unsuccessful retry can add overhead. No changes were made to full-state preparation, sampling, or the public API.

## Fresh-process comparisons

Apple M1 Max, release build based on d845f84 with local changes. Each 22-qubit circuit has 324 gates and 256 scattered amplitude requests. The first nine cases repeat the [existing mixed sweep](../dense-crossover/order-search.md#fresh-mixed-circuits). Shuffled seeds 1200–1211 were reserved for validation until the rule and attempt cap were chosen. These seeds share the same gate distribution. Each cell gives before / after. Times are medians across four alternating pairs of fresh processes, including selection, remapping and readout. Peak RSS is the maximum whole-process high-water mark at four workers across the four timing trials. Fixture parsing and output serialization are outside the timer. Qulacs 0.6.14 and seeded shot checks ran separately. [Measurements and digests](output-boundary.csv)

| Layout | Seed | Method | 1 worker (ms) | 4 workers (ms) | Peak RSS (MiB) | Largest absolute amplitude error |
|---|---:|---|---:|---:|---:|---:|
| original | 53 | Blocks | 41.3 / 41.3 | 12.8 / 12.8 | 37.2 / 37.2 | 5.36e-18 / 5.36e-18 |
| original | 197 | Blocks | 138.0 / 138.0 | 40.7 / 40.7 | 35.1 / 34.8 | 4.24e-18 / 4.24e-18 |
| original | 311 | Blocks | 148.1 / 148.6 | 50.2 / 50.5 | 30.3 / 33.2 | 4.40e-18 / 4.40e-18 |
| layers | 701 | Blocks | 88.3 / 88.3 | 26.6 / 26.5 | 32.5 / 33.4 | 5.45e-18 / 5.45e-18 |
| layers | 809 | Blocks | 51.0 / 51.0 | 15.9 / 15.8 | 37.3 / 37.2 | 7.52e-18 / 7.52e-18 |
| layers | 997 | Blocks | 24.7 / 24.6 | 24.6 / 24.6 | 26.4 / 26.2 | 1.07e-17 / 1.07e-17 |
| shuffled | 701 | Compact → Blocks | 661.7 / 131.9 | 196.6 / 42.5 | 97.2 / 33.9 | 9.66e-10 / 1.09e-17 |
| shuffled | 809 | Blocks | 83.7 / 84.1 | 28.7 / 28.8 | 40.3 / 39.6 | 5.42e-18 / 5.42e-18 |
| shuffled | 997 | Blocks | 98.2 / 98.1 | 33.7 / 33.8 | 43.2 / 45.2 | 5.78e-18 / 5.78e-18 |
| shuffled | 1200 | Blocks | 64.5 / 65.0 | 20.9 / 20.1 | 27.3 / 27.4 | 9.63e-18 / 9.63e-18 |
| shuffled | 1201 | Compact → Blocks | 580.7 / 292.6 | 186.3 / 87.7 | 124.6 / 52.5 | 4.83e-10 / 1.64e-17 |
| shuffled | 1202 | Compact → Blocks | 281.9 / 49.6 | 110.4 / 18.7 | 129.7 / 17.2 | 2.79e-10 / 5.43e-18 |
| shuffled | 1203 | Compact → Blocks | 337.4 / 52.8 | 111.1 / 19.9 | 122.6 / 34.3 | 4.55e-10 / 6.54e-18 |
| shuffled | 1204 | Blocks | 141.9 / 142.9 | 46.9 / 47.1 | 47.4 / 50.3 | 7.52e-18 / 7.52e-18 |
| shuffled | 1205 | Blocks | 80.5 / 80.7 | 25.8 / 25.7 | 35.8 / 36.3 | 1.31e-17 / 1.31e-17 |
| shuffled | 1206 | Compact → Blocks | 464.6 / 84.8 | 154.3 / 29.1 | 126.2 / 30.7 | 7.11e-10 / 7.86e-18 |
| shuffled | 1207 | Blocks | 167.2 / 168.8 | 56.2 / 55.9 | 36.7 / 39.4 | 8.13e-18 / 8.13e-18 |
| shuffled | 1208 | Compact → Blocks | 521.8 / 276.2 | 165.7 / 87.8 | 124.5 / 44.5 | 2.22e-10 / 1.02e-17 |
| shuffled | 1209 | Compact | 574.4 / 584.0 | 186.4 / 188.9 | 123.9 / 123.9 | 3.08e-10 / 3.08e-10 |
| shuffled | 1210 | Compact | 615.8 / 619.3 | 186.4 / 187.9 | 124.0 / 124.0 | 2.86e-10 / 2.86e-10 |
| shuffled | 1211 | Blocks | 133.1 / 132.7 | 43.5 / 43.7 | 41.7 / 44.9 | 1.91e-17 / 1.91e-17 |

At four workers the motivating case improves 4.6× and the five promoted validation cases improve 1.9–5.9×. Seeds 1209 and 1210 remain the most expensive at about 188 ms and 124 MiB each. The separate check of the original priority rules reproduced all 9,992 completed and 3,448 rejected orders from the previous differential test.

## Verification and replay

Across all 21 cases and 5,376 queried amplitudes, six circuits switched from compact to blocks, including five of the seven compact fallbacks among the twelve validation seeds. Their amplitudes changed numerically and agreed more closely with Qulacs. For the other fifteen, method and amplitude bytes matched the previous build exactly. Within each build the amplitude bytes matched across worker counts. After lookup, sampling the authored circuit at seeds 42, 159 and 1027 produced identical ordered sequences for 256 shots each, covering 16,128 shots at each worker count. The scan is specific to selected amplitudes. These timings exclude sampling.

All 403 native core tests passed, including prefix-by-prefix comparisons with explicit sums over internal assignments, complex phases, reversed operands, duplicate requests, parallel disjoint operations, the highest address bit and a tiny mixing angle. Clippy reported the existing 18 warnings. The WebAssembly release build selected blocks on shuffled seed 701 in Node and agreed with Qulacs within 9.56 × 10⁻¹⁸ at all 256 addresses. Browser interaction and deployment were outside this check.

Apply the [reverse patch](output-boundary-baseline.patch) to a disposable copy to recreate the previous solver. Build the same native worker in each tree. Run the comparison from the candidate tree in an environment with NumPy and Qulacs. The driver checks independent amplitudes, paired digests and seeded shots. The WebAssembly check requires the wasm32-unknown-unknown Rust target and Node.

```sh
bench=docs/benchmarks/mixed-boundary
mkdir -p /tmp/output-after
PYTHONPATH="$bench" python3 -c 'from run import build,HERE,Path;build(Path("/tmp/output-after"),HERE/"native_block_lookup.rs",("rayon",))'
# Repeat the build in the baseline copy with /tmp/output-before as its destination.
python3 "$bench/compare_output_boundary.py" /tmp/output-before/worker /tmp/output-after/worker
python3 "$bench/check_output_boundary_web.py"
```
