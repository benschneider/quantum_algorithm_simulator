# Block contraction orders on fully shuffled circuits

All three original 22-qubit fixtures entered the block planner through the product-or-grouped route. Each network contained 98 leaves. The planner found admissible trees for every seed, but their estimated costs exceeded the compact alternative by 32–37×. The search still uses the same 32 MiB retained-cache limit, 64 MiB live-tensor limit, maximum intermediate rank of 20 and ceiling of 96 attempts.

| Seed | Trees within limits / tried, old → new | CNOTs contracted at the inputs | Best block score / compact estimate, old → new | New choice |
|---:|---:|---:|---:|---|
| 701 | 12/96 → 38/96 | 3 | 34.70 → 4.28 | Compact |
| 809 | 14/96 → 44/44 | 8 | 36.50 → 0.26 | Blocks |
| 997 | 19/44 → 47/47 | 15 | 32.04 → 0.91 | Blocks |

The compiler first contracts any CNOT with an independent Z-eigenstate control or X-eigenstate target into its input. The first case applies I or X to the target. The second applies I or Z to the control. The eigenstate's input ket retains its phase. This rule uses exact coefficient comparisons. The planner then prices the chosen streamed tensor and its uncached descendants once per distinct projected key. Previously, evaluation shared that work but the score still charged for repeated queries. The score is a selection heuristic, and its ratio need not match a timing ratio. [Candidate diagnostics](orders.csv)

An exploratory 192-attempt search that also prioritized reduced intermediate growth left the three original networks above the cutoff. Contracting definite inputs first admitted seed 809 on its own. Seed 997 also needed the correction for streamed reuse. [Separate experiments](variants.csv)

## Time and memory

Each cell below reports median milliseconds and median peak process RSS in MiB. The three circuits have 324 gates each and use the same 256 scattered addresses. Four fresh release processes per cell ran on the ten-core M1 Max in shuffled and reversed order. Preparation, selection where applicable, and readout are timed. Qulacs verification and shots ran separately. The direct compact worker calls the public prepared-readout API, bypassing the search. The forced worker accepts the cheapest admissible order even when it exceeds the estimated compact runtime. It uses the same search stopping rule and memory limits as automatic dispatch.

| Seed | Workers | Direct compact, ms / MiB | Forced blocks, ms / MiB | Automatic, ms / MiB | Selected |
|---:|---:|---:|---:|---:|---|
| 701 | 4 | 272.7 / 96.6 | 517.2 / 55.5 | 287.9 / 97.3 | Compact |
| 701 | 10 | 214.5 / 97.0 | 456.8 / 52.8 | 220.4 / 97.8 | Compact |
| 809 | 4 | 227.3 / 132.7 | 33.2 / 46.6 | 33.0 / 47.1 | Blocks |
| 809 | 10 | 183.6 / 131.1 | 26.7 / 51.2 | 27.2 / 50.2 | Blocks |
| 997 | 4 | 83.7 / 64.6 | 38.3 / 48.2 | 39.3 / 47.3 | Blocks |
| 997 | 10 | 77.9 / 65.0 | 40.8 / 52.0 | 38.8 / 52.9 | Blocks |

The six controls continued to select blocks. At ten workers, the three original circuits took 11.2, 33.9 and 40.2 ms (previously 11.3, 35.8 and 40.9 ms). The three random layered circuits took 22.9, 13.8 and 27.8 ms (previously 84.5, 39.4 and 53.5 ms). Each RSS measurement covers the whole process, including buffers outside the planner's tensor estimates. [All 144 timings](timings.csv)

Qulacs evolved each full circuit and supplied the complex reference at every requested address. Across the three shuffled fixtures, maximum absolute error was 1.19 × 10⁻¹⁷ for blocks and 9.66 × 10⁻¹⁰ for compact. Both versions use the authored grouped state for sampling after a lookup. Each of four modes reproduced the pre-change ordered bytes at four and ten workers for 256 shots at RNG seeds 42, 159 and 1027. This checks lookup-to-sampler behavior. [72 shot stream digests](shots.csv)

To replay, save a release build of the previous public lookup worker. In a disposable copy of the new source, apply the [cost override](force-order.patch) and build another copy of the same worker. The driver builds the current automatic and direct compact workers itself. A separate [diagnostic patch](diagnostics.patch) records single-process candidate counts and scores for either version.

```sh
python docs/benchmarks/mixed-boundary/shuffled_orders.py /path/to/previous/worker /path/to/forced/worker /tmp/shuffled-orders
```
