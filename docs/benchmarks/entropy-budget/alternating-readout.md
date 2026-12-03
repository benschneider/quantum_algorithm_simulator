# Alternating-chain readout under 5 GB

## Automatic integration

The public automatic simulator selected two-weight basis readout on all 24 circuits. It retains the paired-site state for other operations and preserves the paired-site sampler’s draw order. End-to-end runtime improved by 1.69–2.28× over the previous automatic MPS build. All 288 guarded workers completed below 5 GB. The largest peak process RSS was 2.79 MB. [Production trials](alternating-readout-production.csv)

| Qubits | Previous auto MPS, ms | New auto, ms | Speedup | Peak RSS, previous / new, MB | Standalone paired / ordered CDF, ms |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.287 | 0.170 | 1.69× | 2.54 / 2.52 | 0.104 / 0.071 |
| 16 | 0.433 | 0.235 | 1.85× | 2.59 / 2.56 | 0.158 / 0.100 |
| 20 | 0.543 | 0.267 | 2.03× | 2.59 / 2.57 | 0.193 / 0.116 |
| 24 | 0.624 | 0.306 | 2.04× | 2.59 / 2.57 | 0.232 / 0.131 |
| 26 | 0.710 | 0.331 | 2.15× | 2.61 / 2.61 | 0.257 / 0.133 |
| 28 | 0.722 | 0.353 | 2.05× | 2.62 / 2.61 | 0.275 / 0.143 |
| 50 | 1.298 | 0.569 | 2.28× | 2.67 / 2.61 | 0.465 / 0.230 |
| 100 | 2.362 | 1.141 | 2.07× | 2.75 / 2.70 | 0.965 / 0.416 |

Each cell is the median of nine fresh native processes, three circuit seeds by three repetitions. All four methods use the same signed circuit, 64 amplitude probes and 768 shots. The timing includes circuit construction, automatic or specialized preparation, lookup and sampling. Method order rotates between repetitions. The oracle runs in a separate process.

At 100 qubits the two automatic builds took 2.113 and 0.905 ms for sampling alone. The standalone paired-order and ordered-CDF variants took 0.894 and 0.347 ms. Both standalone variants store the same small chain representation, and their median additional peak live heap was 83,395 and 83,395 bytes. Their median peak RSS was 2.41 and 2.41 MB. The integrated automatic build used 108,755 bytes of additional peak live heap. Ordered CDF had the lowest elapsed time at every measured width. It consumes one random rank per shot and produces a different sequence for a given seed.

All 18,432 distinct circuit/seed outcomes from the new automatic path matched both the old automatic MPS output and the exact reference, bit for bit in order. All 1,536 complex-amplitude probes matched the rounded exact Gaussian-integer reference, including all 932 forbidden addresses. The previous MPS path had maximum occupied relative error 3.51e-14 and maximum absolute residual 7.75e-17 on forbidden addresses. The standalone ordered-CDF variant matched all 18,432 draws from its own exact reference. Repetitions reuse the same seeds.

### Replay the integration

The measured baseline worker was preserved immediately before integration (SHA-256 `0ad21b60120f322627d66f6374d361b178efefe2082b13e1acde2e0b03c34b1d`). A previous automatic worker can also be built against the MPS implementation in commit `0dfe215`. The measured checkout additionally contained the independent grouped leaf-star changes, and every successful baseline trial reported MPS. The production feature below enables route reporting in the benchmark worker.

```sh
bench="$PWD/docs/benchmarks/entropy-budget"
trial="$(mktemp -d)"
git archive 0dfe215 crates/quantsim_core docs/benchmarks/entropy-budget docs/benchmarks/gate-dominance/src/heap.rs | tar -x -C "$trial"
old_bench="$trial/docs/benchmarks/entropy-budget"
mkdir -p "$old_bench/src/bin"
cp "$bench/Cargo.toml" "$bench/Cargo.lock" "$old_bench/"
cp "$bench/src/bin/alternating_readout.rs" "$old_bench/src/bin/"
cp "$bench/src/alternating_chain.rs" "$bench/src/alternating_reference.rs" "$old_bench/src/"
cargo build --release --locked --offline --manifest-path "$old_bench/Cargo.toml" --target-dir "$trial/target" --bin alternating_readout
cargo test --release --locked --offline --manifest-path "$bench/Cargo.toml" --target-dir target --bin alternating_readout --features report-alternating-route
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --target-dir target --bin alternating_readout --features report-alternating-route
python3 "$bench/run-alternating-readout.py" --baseline-worker "$trial/target/release/alternating_readout"
```

## Earlier standalone experiment

Quantsim automatically selected paired-site MPS for all 24 signed nearest-neighbor chains. The experimental two-weight readout recognized each authored circuit and reproduced the MPS shot sequence. At 100 qubits, median end-to-end runtime fell from 2.392 ms to 0.927 ms, and peak process RSS from 2.74 MB to 2.41 MB. The largest RSS across all 216 measured processes was 2.77 MB. [Raw trials](alternating-readout.csv)

| Qubits | Auto MPS, ms | Two weights, MPS draw order, ms | Auto / two weights | Peak RSS, auto / two weights, MB | Two weights, ordered inverse CDF, ms |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.284 | 0.106 | 2.68× | 2.56 / 2.28 | 0.072 |
| 16 | 0.442 | 0.157 | 2.81× | 2.59 / 2.29 | 0.095 |
| 20 | 0.516 | 0.198 | 2.61× | 2.59 / 2.29 | 0.112 |
| 24 | 0.607 | 0.234 | 2.59× | 2.59 / 2.29 | 0.128 |
| 26 | 0.683 | 0.259 | 2.64× | 2.61 / 2.31 | 0.136 |
| 28 | 0.707 | 0.273 | 2.59× | 2.61 / 2.31 | 0.150 |
| 50 | 1.248 | 0.468 | 2.67× | 2.65 / 2.34 | 0.226 |
| 100 | 2.392 | 0.927 | 2.58× | 2.74 / 2.41 | 0.413 |

Each cell is a median across three signed circuits with three timed repetitions each. The first two timing columns produce the same individual samples for the same seeds. The final column uses one ordered probability draw per shot and has its own reproducible sequence. At 100 qubits, sampling alone took 2.150 ms on auto, 0.863 ms in MPS draw order and 0.353 ms in ordered inverse-CDF mode. Median additional peak live heap for the matched workload was 119,971 bytes on auto and 83,395 bytes on two weights.

## Workload and measurement

Each circuit starts in the default zero state. It applies H on every wire, Z on selected wires, signed nearest-neighbor controlled phases, then H on every odd wire. Circuit seeds 17, 53 and 119 choose the input signs and edge phases. The three possible edge weights are +i, −1 and −i, with −1 authored as two positive quarter turns.

End-to-end timing starts at construction of the common circuit and ends after solver preparation, 64 full complex-amplitude lookups and three batches of 256 full-register shots (seeds 42, 53 and 314159). Outputs include occupied, forbidden and randomly chosen addresses. Both timed paths produce u128 shot words, including the conversion from the public MPS output. Route selection or specialized recognition is included. Test input generation, process launch, evidence serialization and reference checking are outside the timer.

Each timed process ran in native release mode with one Rayon worker and a 5,000,000,000-byte guard. Peak RSS measures the entire solver process, including the output buffer for verification. The independent reference runs in a separate process. The first automatic run for each circuit discovers its route and is excluded from the table. The driver rotates the measurement order between repetitions. Decimal memory units are used throughout. [Measurement driver](run-alternating-readout.py) · [Worker](src/bin/alternating_readout.rs)

## Exact checks

Across the 24 distinct circuits, both matched paths reproduced all 18,432 full-register reference outcomes in order. The separate ordered inverse-CDF mode also matched its 18,432 reference outcomes. Repetitions use the same fixtures and seeds. Of the 1,536 amplitude lookups per path, 932 had zero exact amplitude. The two-weight path returned every probe exactly at the precision of the complex reference. Auto MPS had a maximum relative error of 3.51 × 10⁻¹⁴ on occupied probes and a maximum absolute residual of 7.76 × 10⁻¹⁷ on forbidden probes. Seven of those returned exactly zero.

The amplitude oracle multiplies signed Gaussian-integer factors before normalizing once. The sampling oracle recomputes prefix masses using integer arithmetic for each decision. An exhaustive dense Walsh-transform test at 6, 8 and 10 qubits checks the reference amplitudes and both sampling conventions. [Exact reference](src/alternating_reference.rs)

The experimental readout precomputes the conditional odd-wire output weights for both neighboring even-wire bits. Sampling in MPS site order carries two weights across each cut and takes one draw per pair. Ordered sampling walks the pairs in reverse and uses an exact integer rank, including all 100 address bits at the widest setting. The experiment covers an even-width chain and a terminal independent set in this wire ordering. The timings apply to the measured 64-lookup, 768-shot workload. [Two-weight implementation](src/alternating_chain.rs)

## Replay

Use the previous MPS worker from the integration replay to repeat the earlier comparison on macOS.

```sh
bench=docs/benchmarks/entropy-budget
cargo test --release --locked --offline --manifest-path "$bench/Cargo.toml" --target-dir target --bin alternating_readout
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --target-dir target --bin alternating_readout
python3 "$bench/run-alternating-readout.py" --worker "$trial/target/release/alternating_readout"
```

## Choosing a sampler on eligible chains

This follow-up measures one batch from an already authored circuit. Each timed iteration recognizes the chain, builds any method-specific table or masks, seeds the RNG, allocates the output and returns the sampled words. It excludes circuit authoring, amplitude lookup and construction of a general MPS. Each entry is the median of 30 in-process release measurements across three circuit seeds and ten repetitions with rotating method order. Each measurement averages 128 iterations for 1 or 16 shots and 16 iterations for larger batches. Peak RSS was not measured in this sweep. [All 32 width and batch combinations](alternating-sampling-medians.csv)

| Qubits | Shots | MPS order, scan (µs) | MPS order, table (µs) | Ordered CDF, scan (µs) | Ordered CDF, table (µs) | Direct packed (µs) |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 768 | 71.86 | 42.09 | 42.45 | 23.51 | 14.93 |
| 100 | 1 | 2.26 | 4.56 | 1.75 | 2.13 | 1.45 |
| 100 | 16 | 18.64 | 15.72 | 8.23 | 5.86 | 1.50 |
| 100 | 256 | 282.58 | 200.69 | 116.12 | 69.65 | 6.15 |
| 100 | 768 | 849.72 | 593.89 | 348.60 | 209.24 | 15.93 |

The ordered CDF needs only the next even bit and the leading two bits of the remaining random rank to choose an output pair. Its table stores the output, the start of its interval and the number of rank bits consumed. The MPS-order table uses the previous output pair to recover the incoming weights, then maps the usual per-pair draw to an output. Both tables were cheaper than their respective scans at 16, 256 and 768 shots at every measured width. Both scans were cheaper than building the corresponding table for one shot. At 100 qubits the table entries occupy 1,200 bytes in CDF order and 3,400 bytes in MPS order, excluding vector metadata and the shared chain.

For the direct method the even wires are independent fair bits. Given their values, each odd output is fixed or fair, and all odd outputs are conditionally independent. Two bit planes encode the conditional phase across all odd wires, so a single random word supplies the entire shot through 100 qubits. Direct was fastest in all 32 measured combinations. Its seeded sequence differs from both existing draw orders. The implementation and measurements cover these signed nearest-neighbor chains.

The two table methods each matched 23,040 full-register shots against both the scan and the independent exact reference. Checks include 52 and 54 qubits, bracketing the RNG precision boundary. Direct matched a scalar decoder on 23,040 shots. Exhausting all 1,024 input ranks on each of three 10-qubit circuits also reproduced the exact probability masses for direct sampling and the exact rank-to-address map for ordered CDF. [Experiment and checks](src/alternating_sampling.rs)

Run the regular tests above to check correctness. Run the timing sweep separately with the same Cargo test command and append `-- --ignored --nocapture --test-threads=1`.

## Shared CDF tables and automatic batch selection

Eligible alternating chains have only 64 local sampling configurations. Two signs, four values for each phase edge and two bit orders determine the local probabilities. Quantsim can share the tables across circuits and retain the MPS seed sequence by visiting pairs in their original order. The public sampler estimates work as **pairs × shots**. Below 64 visits it scans up to four local outcomes. From 64 visits it decodes the same random draws through a compile-time table. This is a native benchmark heuristic. The number of sites and shots alone determine the choice once the existing chain recognizer succeeds. The shared MPS-order table occupies 9,792 bytes and each retained site gains a one-byte table key. [Implementation](../../../crates/quantsim_core/src/core/paired_site/alternating.rs)

| 100-qubit production workload | Previous sampling, µs | Selected sampling, µs | Previous total, µs | Selected total, µs |
|---|---:|---:|---:|---:|
| 3 seeds × 1 shot | 4.98 | 5.13 | 189.08 | 187.81 |
| 3 seeds × 4 shots | 16.40 | 13.02 | 201.35 | 197.17 |
| 3 seeds × 16 shots | 57.90 | 43.79 | 241.29 | 226.87 |
| 3 seeds × 256 shots | 889.90 | 663.73 | 1,074.42 | 848.52 |

Each cell is the median of 24 fresh native processes per build (three circuit seeds and eight repetitions with alternating execution order). Totals include authoring the circuit, automatic state preparation, 64 amplitude lookups and three seeded batches. At 256 shots per seed, end-to-end time fell at all eight widths. At one shot, both builds used a scan and end-to-end medians moved in both directions. At 100 qubits and 256 shots per seed, median peak RSS was 2.73 / 2.67 MB and peak workload heap was 108,755 / 108,805 bytes before / after. Across the 24 circuits all 1,536 amplitude probes and all 18,432 full-batch shots matched both the previous build and the exact reference. The shorter batches also matched exactly. [All production medians](alternating-shared-production.csv)

The standalone ordered-CDF experiment uses one rank per shot. It shares a smaller 1,536-byte table and decodes four independent ranks per pass, preserving their output order. At 100 qubits and 768 shots, chain recognition, preparation and sampling took 343.1 µs with the scan, 205.5 µs with a table built per chain and 76.2 µs with the shared table and four ranks. It was the fastest ordered method in every measured batch of four or more shots. Each shared variant matched all 23,040 ordered reference shots. [Ordered CDF sweep](alternating-ordered-shared.csv)

To replay the production comparison, build the previous scan worker and current worker with the route-reporting feature. Pass the previous worker to the driver with `--baseline-worker` and use `--compare-readouts --repeats 8 --shots-per-seed N --output FILE` for N = 1, 4, 16 and 256. Both workers need the optional shot-count argument. To replay the standalone timing, use the release benchmark test command with `time_ordered_readouts -- --ignored --nocapture --test-threads=1`.
