# Cyclotomic amplitude dictionary probe

A separate [indexed amplitude experiment](phase-counting.md) counts interference paths, checks exact cancellations and compares with the public solver through 128 qubits.

The native Rust example evolves H, T (ZPow with exponent 0.25), and CX from the all-zero state. Each basis index stores a 32-bit ID. A dictionary entry holds four arbitrary-precision integer coefficients for powers of ω = exp(iπ/4), with a common denominator of (√2) raised to the number of Hadamards. H sums and subtracts two numerators and increments that exponent. T multiplies a numerator by ω using ω⁴ = −1. CX swaps IDs. This implementation interns equal numerators and caches the outputs of each distinct input pair during one H. The Clifford+T coefficient ring is described by [Giles and Selinger](https://arxiv.org/abs/1212.0506).

Both circuit families begin with H on every wire. Each round shuffles the wires, applies T to alternate wires in that ordering, and applies CX to consecutive pairs. The interference family then applies H to the T wires. The production dense runner and dictionary process the same generated operations and return a full complex-f32 vector and f32 probabilities. The dictionary uses f64 for conversion before rounding to f32. Its exact representation applies to internal evolution.

| Qubits | Family | Rounds | Final palette entries | Dense ms | Dictionary ms | Peak RSS MiB, dense / dictionary |
|---:|---|---:|---:|---:|---:|---:|
| 16 | Phase | 8 | 8 | 10.3 | 3.6 | 3.1 / 3.3 |
| 16 | Interference | 8 | 65,536 | 16.5 | 2,414 | 3.1 / 412.7 |
| 21 | Phase | 4 | 8 | 264.7 | 92.6 | 26.3 / 34.3 |
| 21 | Interference | 2 | 572 | 235.6 | 176.4 | 26.2 / 37.0 |
| 21 | Interference | 4 | 1,048,561 | 405.5 | 17,551 | 26.3 / 2,218.0 |

Medians cover three seeds with one single-threaded release process per seed and route. Time covers state initialization, evolution and full readout. Peak process RSS includes temporary pair and numerator maps and the vector export after timing. The dictionary holds the ID array during materialization. Palette size counts allocated entries in the final table, which can include entries rendered inactive by T. These measurements compare the prototype with the public dense runner. They do not establish a crossover for other compact solvers. [All 60 trials](trials.csv)

The reference evolved all 30 fixtures independently in Qulacs complex128. Maximum absolute dictionary amplitude error after export was 9.36e-10 with no phase alignment. A common inverse-CDF sampler gave 30,719 identical ordered outcomes in 30,720 draws against Qulacs, using 1,024 draws per fixture and seed 314159. This compares exported probability distributions under shared random draws. Two unit tests check exact integer results for interference with a nonadjacent CX and for eight successive T phases.

From the repository root on macOS, run the following with NumPy and Qulacs available to Python. Raw replay measurements go to `target/cyclotomic/trials.csv`.

```sh
python3 docs/benchmarks/cyclotomic/run.py
cargo test --offline --locked --manifest-path crates/quantsim_core/Cargo.toml --example cyclotomic_dictionary
```

## Querying a uniform T/CX phase section

After H on every zero-initialized wire, each amplitude has the same magnitude. Walking back through the section transforms each T operand into a parity mask over the final output bits. The number of satisfied masks modulo eight selects one of eight signed complex amplitudes. The probe packs up to 64 parities per word and precomputes the contribution of each address byte. Full export reuses the high-byte contribution across neighboring addresses for a single packed word. At 21 wires and four rounds, the 44 phase terms require three 256-word lookup tables (6 KiB of table payload). The dictionary uses 8 MiB of basis labels plus its palette.

Sandeep Koranne studied a related storage problem in finite-difference matrices with few distinct nonzero coefficients. His MinSpM representation uses a hash tailored to the sparsity pattern to retrieve coefficients by position. Quantsim’s phase section has full support and uses circuit-derived parities to select among eight phases. Both exploit repeated values to reduce lookup storage. [Koranne, *Sparse Matrix Representations Using Minimal Perfect Hashing*, Sparse Days 2025, slides 5–10](https://sparsedays.cerfacs.fr/wp-content/uploads/sites/72/2025/06/SKORANNE_SPARSEDAYS_2025_MINSPM.pdf#page=5)

| Wires | Rounds | Index | Build µs | One lookup ns | Batch of 1,024 µs | Full export ms |
|---:|---:|---|---:|---:|---:|---:|
| 16 | 2 | section | 4.42 | 1.74 | 1.71 | 0.115 |
| 16 | 2 | labels | 1412.04 | 0.94 | 0.76 | 0.067 |
| 16 | 4 | section | 6.58 | 1.72 | 1.65 | 0.118 |
| 16 | 4 | labels | 2067.12 | 0.93 | 0.72 | 0.069 |
| 16 | 8 | section | 6.12 | 1.66 | 1.62 | 0.117 |
| 16 | 8 | labels | 3481.46 | 0.94 | 0.72 | 0.068 |
| 21 | 2 | section | 6.50 | 1.94 | 1.95 | 3.689 |
| 21 | 2 | labels | 56838.79 | 2.05 | 1.18 | 2.146 |
| 21 | 4 | section | 5.67 | 1.94 | 2.00 | 3.793 |
| 21 | 4 | labels | 86255.46 | 1.60 | 1.08 | 2.111 |

“Labels” is the previous dictionary with its numeric palette prepared at build time. Each result is the median across three trials for each of seeds 53, 103 and 197. Single lookup measures amortized warm throughput over 65,536 pregenerated random indices. Batch lookup uses the same addresses in blocks of 1,024 and writes to a reusable output slice. Full export allocates and fills the complete complex-f32 vector in basis order. It excludes probabilities and file I/O. Build timing starts with the authored circuit in memory. [Timing trials](phase-timings.csv)

For every fixture, the probe rebuilt the phase prefix after the last T layer and queried it after the final CX layer. At the appended H on wire ⌊width/2⌋, it materialized once and continued with the ordinary dense engine. A further CX from the H wire to wire zero tested continued evolution. All four full vectors were checked independently against Qulacs complex128 without phase alignment. All single-address values and the full export at the section boundary also agreed with the dictionary. [Per-checkpoint errors](phase-errors.csv)

Run `python3 docs/benchmarks/cyclotomic/phase_lookup.py` from the repository root with NumPy and Qulacs installed to replay the probe. The probe measures the index directly. The editor integration is measured below.

## Automatic editor stepping

The full-state editor (through 21 wires) recognizes zero input prepared with one built-in H per wire, including preparation spread across disjoint H columns. It indexes the following whole columns of T, S, Z, T† and CX gates. The original benchmark below uses T and CX. At a column containing H or another unsupported operation it exports the phase amplitudes and runs that entire column and the selected tail with the dense engine. Each selection examines the current authored prefix anew. Explicit matrices take their authored semantics. Wider compact readouts use their existing planner.

| 21 wires, 4 rounds | Previous editor (ms) | Automatic phase prefix (ms) |
|---|---:|---:|
| Last T column | 254.7 | 28.6 |
| Last CX column | 266.8 | 28.5 |
| Appended H | 270.2 | 27.0 |
| Following CX | 269.3 | 30.1 |
| Back to last CX in the section | 273.4 | 27.0 |

Measured via the native editor's timestep-selection message, including prefix evolution, full amplitude export, state validation, and readout preparation. Window painting and verification dumps were outside the timer. Each build ran three trials per seed on the same 15 fixtures (16 and 21 wires). The two workers used the same harness and ran sequentially with one Rayon thread, alternating order. Every selected state's full vector was checked against Qulacs complex128 on the first trial for each build and seed, with no phase alignment. The maximum absolute error for the new path was 6.69e-11 within the phase section and 3.30e-10 after handoff. [Individual timings and errors](editor-stepping.csv)

To replay the comparison, compile [the same native worker](editor_worker.rs) against the baseline and current core/UI crates in release mode. Build the release `cyclotomic_dictionary` core example for the fixture generator. From the repository root, run `python3 docs/benchmarks/cyclotomic/editor_steps.py BASELINE_WORKER CURRENT_WORKER` with NumPy and Qulacs installed.

### Mixed phase gates through the H handoff

The index weights each active parity by 1 for T, 2 for S, 4 for Z and −1 for T†, then takes the sum modulo eight. The editor recognizes built-in S (`SqrtZ`), Z, and `ZPow` with the exact exponents 0.25, 0.5, 1 and −0.25. A packed group containing only T gates still needs just one population count.

The mixed replay cycles T, S, Z and T† through the original phase-gate positions, keeping the same shuffled wires, CX pairs, depths and seeds. Both workers use the same harness. The baseline uses the T/CX index from commit `1082f11`. Each cell is the median of nine native timestep selections across three seeds and three trials per seed.

| Selection on 21 qubits, 4 rounds | Previous editor (ms) | Extended index (ms) | Speedup |
|---|---:|---:|---:|
| Last mixed phase column | 268.9 | 30.5 | 8.8× |
| Last CX in the section | 289.1 | 29.3 | 9.9× |
| Appended H | 284.0 | 25.2 | 11.3× |
| Following CX | 284.6 | 27.7 | 10.3× |
| Back to last CX in the section | 287.4 | 28.1 | 10.2× |

Across all 15 mixed fixtures, the full vectors at the five selections agreed with Qulacs 0.6.14 complex128 to a maximum absolute error of 6.69e-11 inside the section and 3.30e-10 at the H and following CX, without global phase alignment. At the H, the speedups for 16 qubits at 2, 4 and 8 rounds were 5.2×, 7.4× and 11.9×. At 21 qubits and 2 rounds the speedup was 7.5×. To replay, add `--mixed` to the command above. The CSV retains the original checkpoint name `last-t` for the last mixed phase column. [Mixed trials and errors](editor-stepping-mixed.csv)

Repeating the original T-only sweep with the same binaries gave 29.6 → 29.5 ms at the last CX and 27.3 → 29.1 ms at the H on 21 qubits and four rounds. [T-only control trials](editor-stepping-t-control.csv)
