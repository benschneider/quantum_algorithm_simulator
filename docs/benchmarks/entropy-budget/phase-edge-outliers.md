# Why one 6,258-qubit graph fit

At the 5 GB boundary, the occupied pair count predicted the result of all 58 saved four-phase graph trials. At 6,258 qubits the only successful mask, 5, had 14,678,609 nonzero pair weights. The native phase builder had room for 14,680,064 keys in its existing hash allocation. Mask 5 had 1,455 entries to spare. The closest failed mask needed 1,191 additional entries. The recorded failed allocation was 838,860,808 bytes with 4,363,514,268 bytes already live. [Counts from the original masks](phase-edge-counts.csv) · [Original capacity trials](phase-capacity.csv)

There are 19,578,153 possible pairs at this width. Independent two-bit pair weights are zero one quarter of the time, so the occupied count is binomial with mean 14,683,614.75 and standard deviation 1,915.96. The probability of staying within this table capacity is about 3.19% for one mask, or 32.27% for at least one of twelve independent masks. This model describes the observed allocation boundary on this build.

## Equal-gate controls

We kept the same 6,258 wires, 19,579,381 authored gates, input signs, and edges incident on the final H. Starting with mask 5, each adjustment moved one primitive quarter turn from a twice-used pair onto an unused pair. This changed two weights and added exactly one occupied table entry. All three circuits had 3,943,073,162 live bytes immediately before evolution.

| Occupied pair keys | Spare slots | Production outcome |
|---:|---:|---|
| 14,680,063 | 1 | Completed at 4.648 GB peak RSS |
| 14,680,064 | 0 | Completed at 4.648 GB peak RSS |
| 14,680,065 | −1 | Allocation refused during evolution |

The input bit-field length and primitive gate count were identical across these engineered controls. The single change in key occupancy crossed the table growth boundary. [Matched trials](phase-edge-controls.csv)

## Smaller wire IDs in the temporary table

An isolated native build stored the pair of physical wire IDs as two `u32` values, matching the circuit gate format. Production uses two `usize` values here, each 64 bits on the test machine. Both builds use the same phase recognition, sampling, circuit layout, and allocator guard. Temporary builds leave the production simulator intact.

All twelve original masks completed at 6,258 qubits with the narrower keys, compared with one of twelve in production. Median peak RSS for the twelve completions was 4.683 GB. On the mask that completed in both builds, peak RSS moved from 4.648 GB to 4.245 GB. The larger allocation still occurs once the table fills, but the narrower entries let it fit inside the budget. This experiment measured recovery at this width.

At 1,024 qubits, all 16 scaled complex probes and 512 ordered full-register shots matched byte for byte across the two builds. At 6,258 qubits, amplitudes underflow. The original winning mask reproduced all 256 ordered shots byte for byte. On the additional completed masks we checked each shot whose hub bit was determined by the exterior phases against the independent interference rule. [Native key trials](phase-edge-native.csv) · [32-bit key trials](phase-edge-u32.csv)

## Replay

The saved mask hashes are in the original capacity CSV. Run on macOS from the repository root with those mask files available in `target/entropy-capacity-masks`. The control generator verifies the hashes before deriving three new masks. Use a fresh output filename to measure again.

```sh
python3 docs/benchmarks/entropy-budget/check-phase-edges.py
python3 docs/benchmarks/entropy-budget/run-phase-capacity.py 6258 --mask-dir target/phase-edge-controls --masks 0 1 2 --output /tmp/edge-controls.csv
python3 docs/benchmarks/entropy-budget/build-phase-edge-probe.py native
python3 docs/benchmarks/entropy-budget/build-phase-edge-probe.py u32
```

Both comparison workers accept the same arguments as the original capacity worker. The `QS_EDGE_READOUT` environment variable selects the binary evidence file for a trial. For example, run this pair for the winning mask.

```sh
for key in native u32; do
    QS_EDGE_READOUT="/tmp/$key-6258-5.bin" python3 docs/benchmarks/entropy-budget/run-phase-capacity.py 6258 \
      --masks 5 --executable "target/phase-edge-probes/$key" --output "/tmp/$key-6258.csv"
done
cmp /tmp/native-6258-5.bin /tmp/u32-6258-5.bin
```

The [signed-star controls](star-outliers.md) isolate the separate fallback when the fifth H acts on a spectator or on a connected wire.
