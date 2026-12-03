# Entropy and the 5 GB memory boundary

December 2, 2026 · 100 qubits · native release · Apple M1 Max · one worker · fresh processes. All 774 cases from the previous production sweep fit again. The extension added 230 trials. Of the combined 1,004 trials, 991 completed and 13 stopped at the live-heap guard.

| Production circuit | Generator bits | Completed | Median peak RSS on completions |
|---|---:|---:|---:|
| Four-phase graph, all pairs randomized | 10,000 | 12/12 | 3.95 MB |
| Same graph, then H on wire 0 | 10,000 | 12/12 | 3.95 MB |
| Signed star, then H on hub and one leaf, 25 edges | 125 | 12/12 | 2.15 GB |
| Same gate pattern, 26 edges | 126 | 12/12 | 4.30 GB |
| Same gate pattern, 27 edges | 127 | 0/12 | Allocation refused |
| Fixed-sign control, same 27 edges and two H gates | 0 | 0/1 | Allocation refused |

The four-phase graph draws 100 input signs, then two bits for each of the 4,950 pairs in lexicographic order. The pair coefficient chooses one of four phases for the all-ones branch: 1, i, −1, or −i. A −1 is written as two +i controlled phases. Each setting can be recovered from the ideal pre-H singleton and pair basis amplitudes, so 10,000 independent fair choices in bits parameterize distinct states. A fixed final H is invertible and preserves this distinction. Each saved trial uses the first 5,050 bits from its previous mask, followed by 4,950 [additional saved bits](phase-entropy-extra-masks.csv). Points below the maximum fix the unused suffix at zero. Peak RSS topped out at 3.97 MB across the 24 full-entropy processes with and without H. The 10,000-bit endpoint exhausts the generator's free choices.

For the star, the two H gates act on **different** wires in the final column and add zero generator bits. The production phase representation handles a single terminal H. Two cause a fallback to grouped dense execution. At 27 edges, joining the hub and 27 leaves requires the old 27-wire and new 28-wire complex128 buffers together (6.44 GB). The guard refuses that allocation, before either final H executes. All twelve randomized runs stopped near 4.30 GB observed RSS. Fixing all signs also stopped at the same join. The matching 27-edge star without the final H gates completed on every mask.

Eight complex amplitude probes per completion gave 7,928 checks. The oracle uses the authored phase and explicitly sums the two or four pre-H amplitudes when checking mixed outputs. Maximum absolute complex error in units of 2⁻⁵⁰ was 5.86 × 10⁻¹⁰ or less over the sweep and below 1.56 × 10⁻¹⁵ on the new four-phase graphs. Each completed worker passed the process-peak cap independently. MB and GB are decimal; the cross in the chart marks a refused request at the budget line.

![Generator entropy and peak process memory](phase-entropy-boundary.png)

[Original cases and boundary extension](phase-entropy-replay.csv) · [Wide stars](phase-entropy-wide.csv) · [New graph and two-H star trials](phase-entropy-boundary.csv)

## Replay

Run on macOS from the repository root with Python and Matplotlib available.

```sh
cargo build --release --locked --manifest-path docs/benchmarks/entropy-budget/Cargo.toml --target-dir target
cd docs/benchmarks/entropy-budget
python3 run.py --budget 5000000000 --output phase-entropy-replay.csv
python3 run.py --budget 5000000000 --wide-stars --output phase-entropy-wide.csv
python3 run.py --budget 5000000000 --phase-boundary --output phase-entropy-boundary.csv
python3 report-phase-boundary.py
```
