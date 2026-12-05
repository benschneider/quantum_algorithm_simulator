# Bounded evaluation of independent circuits

The [angle batch comparison](../chemistry-readout/angle-batch.md) measures per-lane layout reuse on recorded H₂ trials and verifies the resulting optimizer sequence.

December 5, 2026, Apple M1 Max. Following the [pool partition study](batch-workers.md), the public [evaluate_batch function](../../../crates/quantsim_core/src/core/circuit/batch.rs) accepts borrowed circuit references, a positive limit on active evaluations, and a callback. Each callback can choose any prefix, solver, seed and per-circuit budget. Return a full state for later processing or do the readout inside the callback to release the state promptly. Results and errors are returned in input order. All callbacks are independent, so their execution order is unspecified. A panic propagates. This interface is opt-in and leaves single-circuit dispatch unchanged.

The native implementation uses the caller's Rayon pool, or the default pool when invoked externally. The active callback limit applies per invocation. An individual circuit can still use the whole pool for nested gate work. When there are more circuits than lanes, each lane takes a unique output slot under a short lock and releases the lock before evaluating. Thus a completed lane can immediately take another circuit. When every circuit fits, we use an indexed parallel iterator. An empty batch, one job or a limit of one takes the direct sequential path. WebAssembly always evaluates sequentially. All returned outputs are retained. The cap controls temporary live states only when the callback drops them and does not impose a process memory bound. A solver's own buffer limit remains independent.

## Automatic solver with an immediate readout

The [worker](bounded_batch.rs) runs the automatic compact solver for each of eight circuits, reads 32 evenly spaced amplitudes, draws 32 shots with seed 42, encodes the outputs with the planned and final solver names, and drops the state. Equal-size batches use eight distinct seeds with a connected Ry/CX prefix followed by 150 gates. The uneven batch contains an 18-wire matrix circuit, 8-wire product, 17-wire mixed, 9-wire Bell, 16-wire real, 18-wire mixed, 13-wire matrix and 15-wire real. Reverse contains the same jobs in reverse order. The observed backends were grouped, product and stabilizer. The [measurements](bounded-batch.csv) include initial plans and final backends per job.

Serial submits one circuit at a time on a single thread. Direct does the same on the eight-thread pool, with gate parallelism enabled. Cap 1, 2, 4 and 8 use the new API within that same eight-thread pool. Wave 4 processes two consecutive chunks of four in parallel with a barrier between chunks. Each cell gives median wall time in ms for all eight readouts and maximum process peak RSS in MiB across three timed rounds. Each process builds its circuits and pool, warms up once and averages three timed batches. These times include selection, evolution, readout and collection. Startup and full exports are outside the timer. Each policy has its own process. The [driver](compare_bounded_batch.py) shuffles cases and policies with seed 197. A separate verification round precedes timing. Its timing fields have no measured batches.

| Batch | Serial | Direct | Cap 1 | Cap 2 | Cap 4 | Cap 8 | Wave 4 |
|---|---:|---:|---:|---:|---:|---:|---:|
| mixed16 | 52.20 / 7.5 | 28.11 / 8.0 | 28.61 / 8.1 | 17.99 / 12.2 | 13.15 / 16.7 | 8.15 / 20.7 | 13.51 / 16.2 |
| mixed18 | 202.41 / 11.5 | 89.97 / 16.2 | 90.02 / 18.2 | 51.88 / 28.4 | 40.40 / 44.5 | 38.97 / 73.0 | 40.41 / 40.8 |
| real18 | 157.01 / 11.6 | 71.74 / 16.2 | 70.18 / 16.2 | 43.02 / 24.4 | 33.28 / 46.7 | 25.87 / 69.0 | 33.78 / 44.6 |
| matrix18 | 442.59 / 11.5 | 135.75 / 16.1 | 136.03 / 16.1 | 87.35 / 28.3 | 71.77 / 48.5 | 62.56 / 69.0 | 72.10 / 44.6 |
| uneven | 103.95 / 11.6 | 43.00 / 16.2 | 43.51 / 16.2 | 25.01 / 22.3 | 20.00 / 32.3 | 19.98 / 34.5 | 24.71 / 22.3 |
| reverse | 102.49 / 11.7 | 43.43 / 16.2 | 42.47 / 16.3 | 26.16 / 23.2 | 21.84 / 28.5 | 19.86 / 33.6 | 24.93 / 20.5 |

For mixed16, cap 8 gave a 3.45× speedup over direct execution within the same pool, at 20.7 MiB versus 8.0 MiB. For mixed18, cap 4 took 40.40 ms at 44.5 MiB. Raising the cap to eight saved 1.43 ms and added 28.5 MiB. The real and matrix batches benefited more from the higher cap. On the uneven batch cap 4 improved 24.71 → 20.00 ms over wave 4 while raising peak RSS from 22.3 to 32.3 MiB. Reversing the jobs also favored the dynamic queue (24.93 → 21.84 ms). The input order can affect the amount of heavy work remaining near the end. These are results on one host with a warm pool and eight independent jobs. No automatic cap is inferred. The [H₂ runner](../chemistry-readout/workspace-loads.md) keeps its process queue for independent geometries and its sequential dependence between trials within a geometry.

## Verification and replay

For each policy, the [driver](compare_bounded_batch.py) compares framed outputs to the serial results, by digest per job. It checks the timed readout and a separate full export with 256 ordered shots for each of seeds 42, 159 and 1027. The six batches comprise 48 job slots including the reversed jobs, 8,340,992 complex amplitudes in full exports and 36,864 full-export shots per policy. The small readouts cover an additional 1,536 amplitudes and 1,536 shots per policy. Both the initial method and final backend are included in the digest. The driver also verifies that reversing the inputs reverses the output frames. This is a scheduling equivalence check against the direct solver.

```sh
b=docs/benchmarks/dense-crossover
python3 "$b/compare_bounded_batch.py" build /tmp/bounded
python3 "$b/compare_bounded_batch.py" /tmp/bounded/worker
```

The release library and integration suites passed 437 tests. The new tests cover caps, empty and singleton input, nested work in a caller's pool, independent prefix and budget failures, route identity and indexed seeds. The public example passed its documentation test. Clippy completed with 18 existing warnings. The [portable adapter](wasm_batch.rs) verified 28 prefix results under Node across four caps. It checks sequential callback order, errors, amplitudes and seeded shots against direct calls on WebAssembly. This exercises the compiled core independently of the browser UI.

```sh
core=crates/quantsim_core
b=docs/benchmarks/dense-crossover
cargo build --manifest-path "$core/Cargo.toml" --target wasm32-unknown-unknown --release --lib --locked
lib="$core/target/wasm32-unknown-unknown/release"
rustc --edition=2021 --crate-type cdylib --target wasm32-unknown-unknown "$b/wasm_batch.rs" -o /tmp/batch.wasm -C opt-level=3 -L dependency="$lib/deps" -L dependency="$core/target/release/deps" --extern quantsim_core="$lib/libquantsim_core.rlib"
node "$b/check_batch_web.cjs" /tmp/batch.wasm
```
