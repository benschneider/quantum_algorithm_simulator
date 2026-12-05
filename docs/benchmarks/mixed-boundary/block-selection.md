# Selecting local dense blocks for basis amplitudes

The [follow-up timing experiment](probe-selection.md) compares static selection against a short, reusable sample of actual contractions on fresh circuit seeds.

The [native thread sweep](thread-scaling.md) measures how worker count changes the crossover on the same amplitude batches.

This experiment runs a circuit as a tensor network of local dense blocks or expands the Clifford+T prefix into a full native f32 state vector and runs the rest densely. The input is the same circuit and ordered list of requested addresses in both cases. Each local block keeps an index for every binary connection crossing the boundary of the partially contracted circuit. Those indices can span multiple gate layers.

## Decision rule

The prototype folds single-wire gates into adjacent tensors and explores 12 contraction orders. A priority queue updates only pairs affected by each merge. For each candidate, the planner counts how many different projected output addresses each cached subtree must serve. It estimates the number of contractions, complex multiply-accumulates, and tensor elements read or written. The compiled order with the lowest estimated time is reused for execution if it beats the native affine-to-dense estimate. Forced blocks uses the same planner; forced affine skips it.

The cost coefficients are approximate single-worker rates chosen using the earlier seed-53 and seed-197 measurements. The block score in nanoseconds is 4,800 per contraction, 2 per tensor element read or written, and 0.015 per complex multiply-accumulate. The dense estimate in nanoseconds is the full vector length times (3 + 1.15 × number of suffix gates). This estimate covers the gate mix and eligible prefix in this fixture. Neither route is scored using the circuit seed. The 32 MiB cache limit covers retained tensor payload only. [Planner](block_select.py) · [Earlier stage timings](shared-trials.csv)

## Measured choices

Each case ran three times per mode in fresh processes with rotated order. The nine cases used a single native worker on arm64 macOS. Times include constructing tensors, planning and evaluation. The affine route also includes launching the native worker and its file I/O. Input parsing for the Python wrapper, interpreter startup and independent verification are outside the timer. Peak RSS in the CSV is reported per process; the maximum of the Python and native measurements does not give their simultaneous combined usage. [Raw trials](block-trials.csv) · [Driver](block_trials.py)

| Qubits | Rounds | Seed | Addresses | Open bits in largest block | Selected | Decision ms | Auto ms | Forced blocks ms | Forced affine ms | Peak MiB, blocks / affine |
|---:|---:|---:|---|---:|---|---:|---:|---:|---:|---:|
| 18 | 5 | 53 | 256 scattered | 16 | blocks | 9.8 | 59.2 | 59.1 | 74.0 | 56.9 / 28.5 |
| 22 | 1 | 53 | 256 scattered | 6 | blocks | 5.6 | 11.1 | 11.2 | 294.9 | 29.1 / 82.9 |
| 22 | 5 | 53 | 256 scattered | 18 | blocks | 12.5 | 1,087.5 | 1,084.0 | 1,339.3 | 74.8 / 83.1 |
| 22 | 5 | 197 | 256 scattered | 18 | blocks | 12.5 | 898.5 | 893.1 | 1,338.5 | 69.3 / 83.1 |
| 20 | 5 | 311 | 256 scattered | 18 | blocks | 11.3 | 424.1 | 420.7 | 311.1 | 63.1 / 28.5 |
| 22 | 5 | 311 | 256 scattered | 20 | affine | 12.5 | 1,347.9 | 2,682.9 | 1,332.7 | 88.5 / 83.1 |
| 22 | 5 | 53 | 1 scattered | 18 | blocks | 10.9 | 16.7 | 16.7 | 1,336.7 | 43.1 / 83.1 |
| 22 | 5 | 53 | 4096 clustered | 20 | affine | 11.5 | 1,356.6 | 1,181.6 | 1,338.1 | 122.6 / 83.3 |
| 22 | 5 | 53 | 4096 scattered | 18 | affine | 28.7 | 1,365.9 | 17,174.4 | 1,341.8 | 65.3 / 83.3 |

The selector chose the faster forced route on seven of nine cases. At 20 wires on the held-out layout it underestimated the block work. At 22 wires it overestimated the work on 4,096 clustered queries. For 4,096 scattered addresses on the same circuit the extra work was real: blocks took 17.17 s. The largest intermediate alone did not predict batch time or peak process memory. On the two earlier 22-wire, five-round fixtures this cheaper search selected slower contraction orders than the previous 24-order search, even after accounting for the earlier search time. [Previous benchmark](README.md#sharing-contractions-across-256-amplitude-queries)

Across 9,729 fixture/address pairs (three repetitions), the maximum absolute amplitude differences from Qulacs were 9.63e-18 for complex128 local blocks and 2.65e-9 or less for the f32 dense route. Every automatic result matched the selected forced route bit for bit. The two routes have different precision. These results cover indexed amplitudes; the experiment implements no sampling or dispatch in the editor.

## Connected 100-wire circuit

An eight-wire mixed core controls a CX chain across the remaining 92 wires. Each tail wire gets an independent Ry, then a final H on the core control makes the two branches interfere. All 100 wires participate in one connected circuit. For 256 distinct requested amplitudes the largest local tensor had **seven binary indices, 128 complex values, or 2 KiB**. Retained cache payload was 139 KiB. A single fresh process took 25.3 ms to plan and 25.4 ms to evaluate, with 29.8 MiB peak RSS measured before running the independent reference.

The reference evolves the eight-wire core with Qulacs and sums the two possible pre-H control values, including each tail rotation. The same formula was checked against all 2,048 entries of an 11-wire version in Qulacs. All 256 reference amplitudes on the wide circuit were nonzero. Maximum relative error was 2.19e-14. This constructed tail has a narrow boundary. Width alone gives no such guarantee on another circuit. [Wide control and oracle](block_connected.py) · [Measurement](block-connected.csv)

Replay in the NumPy/Qulacs environment from the repository root.

```sh
python docs/benchmarks/mixed-boundary/block_trials.py /tmp/block-trials.csv
python docs/benchmarks/mixed-boundary/block_connected.py
```
