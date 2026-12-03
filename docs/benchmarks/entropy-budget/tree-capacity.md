# Branching-tree entropy capacity under 5 GB

This baseline uses 160-byte operation slots. The [compact storage profile and repeat sweep](authored-storage.md) use 88-byte slots and the same workload.

**13,099,999 source bits fit on all three masks in both wire orders.** That is 6,550,000 qubits. 13,199,999 bits at 6,600,000 qubits yielded 2/3 natural and 2/3 shuffled passes. At 6,750,000 qubits (13,499,999 bits), the guard stopped all six trials. The distance from the all-pass endpoint to the all-stop endpoint is 400,000 bits (3.05% of the passing width). Allocation growth and process RSS can vary with the mask, wire order and host. [Raw trials](tree-capacity.csv)

![Tree source entropy, peak RSS and boundary outcomes](tree-capacity.png)

| Qubits | Source bits | Peak RSS, natural / shuffled (GB) | Simulator time, natural / shuffled (s) |
|---:|---:|---:|---:|
| 500 | 999 | 0.003 / 0.003 | 0.0020 / 0.0023 |
| 50,000 | 99,999 | 0.043 / 0.042 | 0.19 / 0.22 |
| 500,000 | 999,999 | 0.381 / 0.383 | 1.86 / 2.16 |
| 3,000,000 | 5,999,999 | 2.315 / 2.327 | 13.47 / 13.77 |
| 6,550,000 | 13,099,999 | 4.900 / 4.917 | 28.77 / 29.64 |
| 6,600,000 | 13,199,999 | 4.976 / 4.994 (passing runs) | 29.02 / 29.82 (passing runs) |
| 6,750,000 | 13,499,999 | Guard stopped both layouts | No completed time |

Each scaling anchor uses mask 0. At 6,550,000 qubits each median uses all three masks per layout. At 6,600,000 qubits the table gives medians for the two passing masks per layout. Across those six passing trials, the authored circuit used 3.653 GB of live heap. The retained simulator state added 0.452 GB. The packed source needs 1,637,500 bytes when the topology and layout are known. Keeping 256 complete shot words requires at least 209,600,000 output bytes before allocation overhead. [Memory metric definitions](tree-entropy.md)

At 6,600,000 qubits both stopped runs completed all 64 amplitude lookups and reached the RSS cap while collecting shots. At 6,750,000 qubits the live-heap guard stopped every run during state preparation. The 8,000,000-qubit natural-order probe also stopped during preparation.

For context, the earlier **four-phase graph** sweep fit 39,137,536 source bits on all twelve masks under the same budget. Its generator draws two independent bits for every possible edge, and its circuit has a single terminal Hadamard. The generator and readout workload determine how many input bits fit. [Four-phase sweep](phase-capacity.md)

## What was swept

Every n-qubit fixture uses the same breadth-first binary-tree rule, one signed input per wire, one controlled phase of +i or −i per edge, and a terminal Hadamard on each odd-depth vertex. Each run enables all n signs and all n−1 edge choices. With the layout and width given, the ensemble has exactly **2n−1 bits of source entropy**. Enlarging the tree increases this entropy. Changing the saved mask selects another circuit from the ensemble at the same entropy. The physical permutation uses seed 4517 in the shuffled runs. [Source model and 500-qubit inversion check](tree-entropy.md)

Each fresh native process authors the circuit, executes the public automatic selector, looks up 64 amplitudes (32 addresses explicitly on support), and returns 256 full-register shots using seed 42. Probes are generated one at a time so the measurement avoids retaining large text evidence. Timed simulator work includes authoring, evolution, amplitude lookup and sampling. Whole-process memory also includes the fixture, output and independent verification. The benchmark uses a decimal 5,000,000,000-byte limit, guarding live requested heap and projected RSS for large allocations, with an external RSS watchdog and OS peak measurement. A refused allocation can leave a measured RSS below 5 GB. [Worker](src/bin/tree_capacity.rs) · [Driver](run-tree-capacity.py)

At 500 qubits the independent integer oracle matched all 384 complex probes and all 1,536 seeded shots across both layouts and three capacity masks. Near capacity the occupied amplitudes in the probe set round to zero in binary64. The capacity worker records those separately from forbidden addresses. It also verifies every forced target bit in every returned shot, using the sampled neighboring controls and the authored signs and edge phases. Across the 20 completed trials, all 4,757,093,013 forced target-bit checks passed. [500-qubit checker](src/bin/tree_verify.rs)

## Replay

Build the native release worker on macOS. The driver reuses the 8 MiB random mask files from the earlier four-phase sweep, records their SHA-256 digests and runs one worker at a time. Copy the archived masks to reproduce the same individual circuits on a second machine. A new set of random masks tests the same ensemble.

```sh
bench=docs/benchmarks/entropy-budget
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --target-dir target --bin tree_capacity
python3 "$bench/run-tree-capacity.py" 500 50000 500000 --layouts natural --output target/tree-capacity-replay.csv
```

For the endpoint trials run the same driver at widths 6550000, 6600000 and 6750000 with `--masks 0 1 2` and both default layouts.
