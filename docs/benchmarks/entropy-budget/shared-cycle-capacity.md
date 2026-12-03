# Shared-control cycle capacity under 5 GB

**16,699,999 source bits fit on all three masks in both layouts.** At 8,350,000 qubits all six processes completed. At 8,400,000 qubits (16,799,999 bits) every run reached the live-heap guard during automatic evolution. These tested endpoints bracket the transition within 100,000 bits (0.60% of the passing width). [Native trials](shared-cycle-capacity.csv)

| Qubits | Source bits | Passed natural / shuffled | Peak RSS natural / shuffled (GB) | Simulator time natural / shuffled (s) |
|---:|---:|---|---:|---:|
| 500 | 999 | 1/1 · 1/1 | 0.003 / 0.003 | 0.002 / 0.002 |
| 500,000 | 999,999 | 1/1 · 1/1 | 0.315 / 0.295 | 2.01 / 1.96 |
| 8,000,000 | 15,999,999 | 1/1 · 1/1 | 4.811 / 4.481 | 32.66 / 32.27 |
| 8,250,000 | 16,499,999 | 1/1 · 1/1 | 4.916 / 4.597 | 33.68 / 33.29 |
| 8,350,000 | 16,699,999 | 3/3 · 3/3 | 4.923 / 4.670 | 34.04 / 33.82 |
| 8,400,000 | 16,799,999 | 0/3 · 0/3 | 4.551 / 3.915 | Guard |
| 8,500,000 | 16,999,999 | 0/1 · 0/1 | 4.590 / 3.938 | Guard |

RSS is the decimal GB process high-water mark. Refused runs can peak below the cap because the allocator checks the next request. Times are simulator work, including authoring, with medians over masks at the replicated widths. At 8.35 million qubits, median whole-process time including independent verification was 60.85 s natural and 63.64 s shuffled. The logical source packs into 2,087,500 bytes and the returned queryable state used 535,095,304 live heap bytes on all six trials.

The tree control on the same core and archived mask 0 completed at 8,690,000 qubits (17,379,999 bits) in both orders, at 4.872 / 4.684 GB peak RSS. The earlier three-mask tree sweep also passed at that width. With the previous single-cycle solver, the shared-control fixtures had already exhausted the 5 GB allocation budget at 54 and 100 qubits. [Current tree control](cycle-tree-capacity-control.csv) · [Historical tree boundary](authored-storage.md) · [Matched two-cycle baseline](shared-cycle-readout.md)

## Where the next allocation stops

On mask 0, adding 50,000 qubits across the measured boundary increased the authored circuit heap by **948.42 MB**. An authoring-only profile attributes **733.81 MB** to extra unused gate slots and **201.33 MB** to growth of the outer column vector. Together these explain 98.6% of the jump. The additional occupied gates used 13.19 MB. This is a measured opportunity to reduce construction overhead before changing the phase solver. [Allocation profile](shared-cycle-authored.csv)

## Source and readout

An even-width alternating path has two extra controlled quarter turns. Moving along the path, the two cycles meet at one exterior control. The topology, both extra turns, terminal H layer and wire permutation are fixed for a given width and layout. The source chooses one sign per input and one phase sign for each of the original path edges. With independent fair choices the ensemble has **2n−1 source bits** at width n. The same three archived masks as the tree sweep supply reproducible realizations. Their hashes are in the [capacity trials](shared-cycle-capacity.csv).

Every sign choice survives in the ideal state. Before the final H layer, single-bit addresses determine the input signs and two-bit addresses on path edges determine their phase signs. The fixed final layer is invertible. This counts information specifying the circuit within this known family. Its packed size at a given width is ⌈(2n−1)/8⌉ bytes.

Each fresh native process authors the circuit, runs the public automatic solver, queries 64 amplitudes and returns 256 full-width shots with seed 42. Half the addresses are generated on support. Even when a nonzero amplitude rounds to zero in binary64, the independent checker distinguishes it from a forbidden address in the CSV. At these wide settings, seeded shot equality provides a separate check of the simulated distribution. Every exterior draw, forced target bit and random target draw in every returned shot is checked in order. The capacity workload follows the [original tree sweep](tree-capacity.md); the separate cold minimum-address query is measured in the [cycle readout benchmark](shared-cycle-readout.md).

As a cross-check at 500 qubits, the capacity worker's binary output matched the earlier cycle worker byte for byte over three masks and both layouts. The independent integer oracle reproduced all 384 complex probes and 1,536 ordered shots exactly.

## Replay

The extended capacity worker and the tree control were built against simulator commit `6bd5a8e`. Their binary hashes and the input mask hashes are recorded in the CSVs. Use the archived masks and a fresh output path to reproduce the same circuits. The worker and driver enforce the suite's decimal 5,000,000,000-byte budget on macOS.

```sh
bench=docs/benchmarks/entropy-budget
cargo build --release --locked --offline --manifest-path "$bench/Cargo.toml" --target-dir target --bin tree_capacity
python3 "$bench/run-tree-capacity.py" 500 500000 8000000 8250000 8500000 --family shared --masks 0 --output target/shared-capacity-replay.csv
python3 "$bench/run-tree-capacity.py" 8350000 8400000 --family shared --masks 0 1 2 --output target/shared-capacity-replay.csv
python3 "$bench/run-tree-capacity.py" 8690000 --family tree --masks 0 --output target/cycle-tree-control-replay.csv
for width in 8350000 8400000; do
  target/release/tree_capacity "$width" natural target/entropy-capacity-masks/mask-0.bin --family shared profile-storage
done
```
