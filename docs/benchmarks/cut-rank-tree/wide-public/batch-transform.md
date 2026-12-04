# Indexed Walsh transforms on embedded graph phases

December 4, 2026. Sixteen interacting wires in a 160-wire register previously changed from a local tree contraction to grouped evolution at 2,857 queries. Building all four exact Walsh coefficient vectors on the free wires reduced that batch from 13.622 to 1.062 ms. The same logical graph in 16-, 64- and 128-wire registers also benefits. The narrow selector can retain its cheaper linear cut-rank contraction for smaller batches.

The compiler substitutes each pinned wire's output bit into the graph phase, producing a sign character on the remaining variables and a global phase. Changing the pinned bits or the requested output changes the character used to address the table. One table thus serves the batch, including a remapped physical wire above 128. The largest allowed table has 18 free bits, with 4 MiB of four-component i32 coefficients. Per query, the solver projects the requested address, reads one entry, rotates it by the global phase and applies the Hadamard normalization. [Solver](../../../../crates/quantsim_core/src/core/compact/phase_walsh.rs)

## Public comparison

Single-worker medians from three fresh processes per build and workload on an Apple M1 Max. Timings include public selection, table construction or fallback evolution, and all returned amplitudes after reading the authored circuit and queries. Peak RSS includes process startup, input and output. The same 256 MiB allocation guard applied to every process. The previous, automatic and forced builds rotated trial order. [675 timed processes](batch-transform.csv) · [Fixtures and independent reference](batch-transform.py)

| Circuit | Register / free wires | Queries | Previous ms | Automatic ms | Previous / automatic peak MiB | Automatic route |
|---|---:|---:|---:|---:|---:|---|
| Ten-cycle joined to six wires | 160 / 16 | 128 | 0.507 | 0.515 | 2.66 / 2.62 | Tree |
| Same | 160 / 16 | 256 | 0.975 | 0.867 | 2.70 / 3.72 | Walsh |
| Same | 160 / 16 | 2,856 | 9.653 | 1.049 | 3.03 / 3.97 | Walsh |
| Same | 160 / 16 | 2,857 | 13.622 | 1.062 | 5.47 / 3.97 | Walsh |
| Same | 160 / 16 | 8,192 | 15.698 | 1.541 | 5.81 / 4.48 | Walsh |
| Random eight-wire graph joined to nine wires | 241 / 17 | 4,096 | 18.923 | 2.021 | 3.28 / 5.20 | Walsh |
| Same | 241 / 17 | 8,192 | 32.845 | 2.381 | 7.83 / 5.69 | Walsh |
| Dense random graph | 192 / 18 | 1 | 25.674 | 3.434 | 11.16 / 6.92 | Walsh |
| Same | 192 / 18 | 4,096 | 27.178 | 3.800 | 11.58 / 7.42 | Walsh |
| Dense random graph above the table cap | 192 / 19 | 4,096 | 71.300 | 70.324 | 19.61 / 19.53 | Compact |
| Three additional pinned wires, terminal SWAP and X | 223 / 16 | 4,096 | 13.218 | 1.540 | 3.34 / 4.27 | Walsh |
| Disjoint pairs | 165 / 16 | 4,096 | 1.572 | 1.572 | 3.25 / 3.20 | Compact |
| Continuous Ry after final H | 160 / 16 | 4,096 | 14.090 | 13.937 | 5.44 / 5.34 | Compact |

The second comparison packs the same ten-cycle fixture into smaller physical registers while preserving its wire order, phase gates and query stream. At 256 queries the three narrow registers chose CutRank, taking 0.444–0.451 ms. Forcing the transform at 256 on 64 wires took 0.828 ms. At 4,096 queries all four layouts chose GraphPhaseWalsh.

| Physical register | Interacting wires | Queries | Previous ms | Automatic ms | Previous / automatic peak MiB |
|---:|---:|---:|---:|---:|---:|
| 16 | 16 | 4,096 | 17.947 | 1.002 | 5.86 / 3.84 |
| 64 | 16 | 4,096 | 18.480 | 1.004 | 5.92 / 3.84 |
| 128 | 16 | 4,096 | 19.195 | 1.019 | 6.06 / 3.98 |
| 160 | 16 | 4,096 | 14.505 | 1.175 | 5.44 / 4.08 |

The wide selector considers a full transform when there are at least 32 queries and 256 times the query count reaches the number of free-bit assignments. The narrow selector also prices the actual linear transitions. When a structured contraction declines, the selector can compare transform work with estimated grouped amplitude visits. This rule admits the dense 18-wire graph even for one query. On the 160-wire ten-cycle, 128 queries took 0.515 ms on the chosen tree versus 0.821 ms with forced Walsh. The threshold remains conservative on the 17-free-wire fixture at 511 queries, where the tree took 2.547 ms versus 1.713 ms with forced Walsh.

## Correctness and replay

The reference enumerates the authored graph's phase on every active computational path, keeps four signed integer coefficient vectors and applies independent sum-and-difference stages only on the free wires. Direct character sums validate the first three reference addresses per fixture. Conversion to physical complex amplitudes uses high-precision decimal arithmetic. The Ry control then applies its specified rotation to the independently calculated amplitude pair. The pinned control includes an exact zero on a physical spectator after remapping and a duplicated address.

Across 75 workloads the reference checked 134,104 amplitude positions per build, including repeated prefixes of the sweep. Maximum absolute error among automatic Walsh results was 4.91 × 10⁻¹⁸. Maximum absolute error on the continuous Ry control was 1.45 × 10⁻¹⁰. CutRank, CutRankTree and Compact outputs were byte-identical across previous and automatic builds whenever both selected the same method. The harness measures indexed amplitudes. [Method selection and raw output digests](batch-transform.csv)

Build the public worker with the existing wide graph harness against the prior and current core. The additional forced worker uses an isolated current core. Set PhaseTable::pays_for_batch to return true, and in the linear cut-rank selector decline the linear candidate whenever fits is true. Keep every graph, width and other eligibility check. The recorded SHA-256 digests for previous, automatic and forced workers are `ecb0f4d309982c7560cda800b2554467d90b6b74b131b5d3a270e4f3916851f9`, `23bdac1d085944eb9bc061d4b2428310bb76079f779c40d1a0cb6310afe83ce2` and `e3a7e58f42391156146d9fda49992e6b11bc6a86e7f2b4de9cf4118c83ab46af`. Run from this directory with NumPy installed.

```sh
python3 bench.py --build /tmp/batch-before --core /path/to/before/crates/quantsim_core
python3 bench.py --build /tmp/batch-after --core /path/to/after/crates/quantsim_core
python3 bench.py --build /tmp/batch-forced --core /path/to/forced/crates/quantsim_core
python3 batch-transform.py --before /tmp/batch-before/worker --after /tmp/batch-after/worker --forced /tmp/batch-forced/worker --out /tmp/batch-transform.csv
```
