# Repeated application of a sparse custom gate

December 2, 2026. The experiment applies a fixed four-entry-per-row unitary to every wire of a dense complex32 register. Rows and columns of phased four-point Fourier blocks are independently permuted, following the existing `mix4` fixture formula in the kernel's index order. The prepared input is a normalized seeded complex vector.

| Gate width | Applications | Production CSR, ms | Direct CSR rows, ms | Hashed values, ms | Peak RSS, MiB (all three) |
|---:|---:|---:|---:|---:|---:|
| 12 | 1 | 0.103 | 0.100 | 0.126 | 2.25 |
| 12 | 16 | 0.453 | 0.393 | 0.451 | 2.28 |
| 12 | 64 | 1.565 | 1.329 | 1.485 | 2.28 |
| 18 | 1 | 6.30 | 6.17 | 7.63 | 23.95 |
| 18 | 16 | 28.55 | 24.82 | 28.67 | 23.95 |
| 18 | 64 | 99.38 | 84.52 | 95.06 | 23.95 |

Medians of six fresh processes on arm64 macOS 27.2.1, one worker, cycling through all six method orders. Total time includes generating and validating the same CSR, any hash search and conversion, and all applications. State preparation, correctness checks, input parsing and circuit dispatch are outside the timer. Peak RSS includes the input state and all stages in that process. The production column uses exactly the CSR × vector operation that the dense engine dispatches for a gate occupying the whole register. Both experimental implementations allocate the output vector each pass and accumulate coefficients in the same order. The direct CSR loop is the matched control for removing the values array.

The hash experiment keeps exact CSR row offsets and column indices. It tests projections of low row and column bits, smallest table first (limit 256 entries). Every pair of stored positions mapping to the same slot must have bit-identical coefficients. For this fixture 64 slots suffice. This is a narrow coordinate-hash experiment inspired by [Koranne's slides, pp. 8–9](https://sparsedays.cerfacs.fr/wp-content/uploads/sites/72/2025/06/SKORANNE_SPARSEDAYS_2025_MINSPM.pdf#page=8). It operates on stored nonzeros and uses CSR to determine support. An extra phase flip on one row makes the 12- and 18-qubit fixtures fail the exact hash admission test.

At 18 qubits the retained operator arrays shrank from 18,874,376 bytes to 10,486,280 bytes, a 44.4% reduction. Conversion took about 1.39 ms. Building the hash from the complete CSR preserved the same 23.95 MiB process high-water mark. Across 64 applications, the hash took 88.94 ms for evolution alone, versus 79.79 ms for direct CSR and 94.63 ms for production. This separates the reduction in retained storage from the gain available by simplifying the multiply loop. The narrow experiment measures full-register application of one regular unitary. Public circuit preparation, partial-register applications, arbitrary sparse gates and general signed-zero or exceptional-value behavior would require separate coverage before replacing a production kernel.

Verification checked both candidates against production after each of 64 applications for both widths. All 17,039,360 complex amplitudes per candidate matched bit for bit, including component sign bits. Timing and verification ran in separate processes.

[Release probe](../../../crates/quantsim_core/examples/sparse_gate_hash.rs) · [Timing driver](compare-hash.py) · [108 raw trials](hash-trials.csv)

From the repository root on macOS or Linux:

```sh
cargo build --offline --locked --release --manifest-path crates/quantsim_core/Cargo.toml --example sparse_gate_hash
python3 docs/benchmarks/sparse-custom-gates/compare-hash.py crates/quantsim_core/target/release/examples/sparse_gate_hash /tmp/sparse-hash-trials.csv
```
