# Stim on the original Clifford prefix

Each 22-qubit mixed fixture contains 22 H, 76 CNOT, six T, 110 Ry and 110 Rz gates. The first 43 gates are Clifford operations and the 44th is T. Stim 1.15.0 rejects each full circuit at T. The following comparison uses the original first 43 gates and the original 256 scattered addresses for each seed. [Stim's supported circuit class](https://github.com/quantumlib/Stim#what-is-stim)

| Seed | Quantsim tableau prep (µs) | Stim tableau prep (µs) | Quantsim public batch including prep (ms) | Stim full export and gather including prep (s) | Peak RSS, Quantsim batch / Stim (MiB) |
|---:|---:|---:|---:|---:|---:|
| 53 | 12.5 | 13.4 | 0.1115 | 22.30 | 2.45 / 99.99 |
| 197 | 11.7 | 12.1 | 0.1072 | 22.43 | 2.45 / 99.90 |
| 311 | 11.0 | 13.5 | 0.1006 | 22.43 | 2.45 / 99.89 |

The largest absolute complex-amplitude error against Qulacs was 8.67 × 10⁻¹⁹ across all 768 circuit/address pairs for each method. The memory figures include the native Rust worker for Quantsim and the Python interpreter, NumPy and Stim for the Stim worker.

The Quantsim compact worker times automatic tableau preparation separately from building its stabilizer amplitude index and querying it. A second Quantsim worker exercises the public physical-amplitude batch API used for the full mixed-circuit benchmark. The Stim Python worker times simulator construction and evolution, then calls `state_vector(endian="little")` once and gathers the same addresses. That public export materializes all 4,194,304 complex64 entries. The array alone occupies 32 MiB. Both engines give the same phase convention on these prefixes because the all-zero address has positive amplitude.

Each median uses six fresh processes, covering all six orders of the three workers. We used one worker and excluded parsing, process startup, imports, output serialization and verification from the timers. Stim preparation includes the Python call into the native simulator. RSS in the raw trials includes the full process. Qulacs independently evolved each untouched prefix and checked every returned complex value. [Driver](../stim_prefix.py) · [Raw stage timings and peak RSS](stim-prefix.csv)

Run `python docs/benchmarks/mixed-boundary/stim_prefix.py` from the repository root with Stim 1.15.0, NumPy and Qulacs available.
