# Compact authored operations at the 5 GB boundary

Moving the optional matrix behind a pointer reduced authored heap by **42.36%** on the previous 6,550,000-qubit endpoint. The largest tested width to complete on all three masks in both layouts rose from **6,550,000 to 8,690,000 qubits**, or **13,099,999 to 17,379,999 source bits** (+32.7%). [Original sweep](tree-capacity.md) · [Compact sweep trials](tree-compact-capacity.csv)

![Authored storage breakdown and tree capacity before and after](authored-storage.png)

## Capacity and readout workload

| Qubits | Source bits | Natural order | Shuffled order |
|---:|---:|---|---|
| 8,690,000 | 17,379,999 | 3/3 passed, 4.667 GB, 32.0 s | 3/3 passed, 4.692 GB, 33.4 s |
| 8,750,000 | 17,499,999 | 3/3 passed, 4.661 GB, 32.2 s | 0/3 passed |
| 8,810,000 | 17,619,999 | 0/3 passed | 0/3 passed |

Each completed cell gives median peak RSS and median total simulator time over its passing masks. Each run authors the same signed binary tree, evolves it through the automatic selector, looks up 64 amplitudes and returns 256 full-register shots. The generator entropy is 2n−1 bits conditional on the known topology and layout. The existing decimal 5 GB live-heap guard, RSS watchdog and fresh-process protocol were used throughout. At 8,810,000 qubits all six trials reached the live-heap guard during automatic evolution. Their last measured RSS was below 5 GB when the allocator refused the next request. Time excludes evidence writes and oracle checks. Before and compact sweeps ran separately, with host load varying between runs.

At 6,550,000 qubits on matched mask 0, peak process RSS was **4.939 / 4.963 GB** before and **3.612 / 3.634 GB** with compact operations (natural / shuffled). Both retained simulator states used 452,295,240 bytes. Buffer capacity and the resident-set high-water mark measure different costs. At 6.55 and 6.75 million qubits the measured shuffled-minus-natural difference in peak live heap was 4n+1 bytes. The worker retains a physical permutation of n four-byte wire IDs for shuffled input.

### Matched widths from the original sweep

Whole-process peak RSS in decimal GB, using mask 0 in fresh processes. A stopped run did not complete the full readout.

| Qubits | Natural, previous | Natural, compact | Shuffled, previous | Shuffled, compact |
|---:|---:|---:|---:|---:|
| 500 | 0.003 | 0.003 | 0.003 | 0.003 |
| 50,000 | 0.043 | 0.033 | 0.042 | 0.034 |
| 500,000 | 0.381 | 0.282 | 0.383 | 0.285 |
| 3,000,000 | 2.315 | 1.684 | 2.327 | 1.697 |
| 6,550,000 | 4.939 | 3.612 | 4.963 | 3.634 |
| 6,600,000 | Stopped | 3.580 | Stopped | 3.598 |
| 6,750,000 | Stopped | 3.674 | Stopped | 3.691 |

## What occupied the authored heap

The 6,550,000-qubit natural-order circuit (mask 0) had 6,550,002 columns, 19,169,919 gates, and capacity for 21,488,607 operations. Every target and parameter list fit inside its operation. No gate had a label or explicit matrix. The old optional matrix occupied 80 bytes per slot and the new optional box occupies 8. Multiplying those 72 saved bytes by the number of slots accounts for the full reduction. [Profile counters](tree-authored-profile.csv)

| Live requested heap | Previous | Compact |
|---|---:|---:|
| Occupied operation slots | 3,067,187,040 B | 1,686,952,872 B |
| Spare operation slots | 370,990,080 B | 204,044,544 B |
| Outer column vector | 201,326,592 B | 201,326,592 B |
| Wire roles, preparations and registry | 13,106,147 B | 13,106,147 B |
| **Total** | **3,652,609,859 B** | **2,105,430,155 B** |

The optional matrix field accounts for 1,719,088,560 bytes within the first two rows of the previous column. Gates which actually carry a matrix now allocate it separately. `Operation::new`, the gate registry and saved circuit JSON keep their existing behavior. Direct Rust field assignments take `Some(Box::new(matrix))`, and callers can borrow the matrix with `as_deref()`. This is a Rust source compatibility change. [Operation definition](../../../crates/quantsim_core/src/core/types.rs) · [Earlier isolated prototype](../boxed-operation-matrix.patch)

The compact circuit's authored heap increased by 588,225,344 bytes between 8.30 and 8.40 million qubits. A second author-only profile attributed 363,717,200 bytes to spare gate slots, 201,326,592 bytes to the outer column vector doubling in capacity, 22,981,552 bytes to additional occupied operations and 200,000 bytes to wire metadata. A linear extrapolation from smaller trees misses this step.

## Correctness

At 6,550,000 qubits, mask 0 and seed 42, each build wrote 64 complex binary64 values and 256 full-register samples in little-endian order. Byte comparison passed for both natural and shuffled wire order. Each file contained 209,601,024 bytes. At this width the occupied probes underflow in binary64. Six 500-qubit fixtures therefore checked representable occupied amplitudes and six 10-qubit fixtures checked the entire state. Both builds also produced byte-identical evidence at 50,000 qubits across three masks and both layouts. [Small and wide replay records](compact-storage-replay.csv)

At 500 qubits all 384 probed amplitudes matched the independent reference exactly. At 10 qubits all 1,024 basis amplitudes per fixture matched the previous build byte for byte, and the maximum occupied relative error against the dense oracle was 6.29 × 10⁻¹⁶. Across both widths the 3,072 seeded shots matched the independent oracle. Of the 38 compact sweep trials, 26 completed and 12 stopped during evolution. The completed trials passed 7,309,729,509 checks of target bits fixed by their neighboring sampled controls. [Worker and binary evidence writer](src/bin/tree_capacity.rs)

## Cost on explicit matrices

A control fills 20,001 one-operation columns on one qubit with X, using built-in definitions or independent matrices attached to each operation. Each build runs the normal dense executor, asserts the exact final state, and uses a fresh process with the same allocation meter. Values are medians of 12 processes per build and mode with alternating execution order. The total time includes constructing the 20,001 operations, preparing and evolving them. [Control worker](src/bin/matrix_storage.rs) · [Control trials](matrix-storage-controls.csv)

| Operation | Authored heap, before / compact (MB) | Total, before / compact (ms) | Peak RSS, before / compact (MB) |
|---|---:|---:|---:|
| builtin | 3.680 / 2.240 | 6.68 / 7.22 | 11.04 / 10.11 |
| dense | 4.320 / 4.480 | 6.77 / 7.42 | 11.70 / 12.39 |
| sparse | 4.800 / 4.960 | 5.60 / 6.23 | 12.32 / 13.03 |

When every gate has an explicit matrix, the measured authored heap grows by exactly 8 bytes per gate. The boxed payload still occupies 80 bytes, and the operation stores its pointer. Dense execution can also allocate matrices while preparing built-ins. A speedup in dense execution cannot be inferred from the smaller authored records.

## Replay

Build the release `tree_capacity` worker in each checkout with the entropy budget manifest. Pass `profile-storage` after the mask filename to print the allocation accounting without simulating. Pass each binary to the [capacity driver](run-tree-capacity.py) via `--executable` and a separate `--output` path. Use both default wire orders, `--masks 0 1 2` and widths 8690000, 8750000, 8810000 for the replicated compact boundary. For binary equality at 6,550,000 qubits, set `TREE_CAPACITY_EVIDENCE` to a separate output file per build and layout, run mask 0 with the same seed, and compare the two files within each layout. The baseline source was frozen before the change, including the existing uncommitted forest readout work.

The matrix control uses `compare-matrix-storage.py --before OLD --after NEW --output CSV` with a `matrix_storage` release worker built against each core. Generate the figure with `python3 report-authored-storage.py` from this directory.
