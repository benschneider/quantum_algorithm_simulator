# Seeded sampling on the grid and its complement

December 4, 2026. The public compact-state sampler reproduced all 1,536 ordered shots that the previous build returned. The complete 160-qubit circuits hit the 256 MiB guard in both builds before returning any shots. A separate check used public amplitude queries to sample all 160 output bits and compared the decisions against an independent transfer calculation. [Full-grid measurement checks](grid-marginals.md)

Each row combines the grid and its dense complement in logical and shuffled order, with 128 shots per circuit, seed 137. The 160-qubit controls keep the 6 × 10 core and all 100 exterior wires. Only the number of gates from the terminal Hadamard layer changes. The 19-qubit controls join a 6 × 3 core to one exterior wire.

| Qubits | Final Hadamards | Public sampling result per build | Reference | New worker peak RSS |
|---:|---:|---|---|---:|
| 160 | 0 | 512 shots matched the prior build | Previous ordered bit strings | 3.75–3.92 MiB |
| 160 | 1 | 512 shots matched the prior build | Analytic Born probability on the transformed wire, given the unchanged exterior draw | 3.80–4.08 MiB |
| 160 | 160 | All four stopped before returning shots | No public sample stream available | 7.81–7.84 MiB grid, 131.97–132.05 MiB complement |
| 19 | 19 | 512 shots matched the prior build | Independent full-distribution inverse CDF | 15.00–15.03 MiB grid, 18.97–19.02 MiB complement |

Peak RSS gives the observed footprint when each worker finished or rejected its next allocation. The ordinary grid stopped at the live-heap guard and the complement at the projected RSS guard. Both use a limit of 256 MiB. [Per-process results and ordered shot digests](grid-public-shots.csv)

The follow-up tested where the ordinary sampler first reaches the guard on these 160 wires. We applied two terminal Hadamards to neighboring core wires, opposite core corners, one core and one exterior wire, or two exterior wires. All 16 graph, order and placement combinations stopped in both builds. The 0-H, 1-H and fully measured 19-wire controls reproduced all 1,536 earlier ordered shots per build, including 1,024 independently checked shots. The full 160-wire runs still stopped. Replay the command below with `--pair-locations` to include these cases. [Wider ordinary sampler results](wider-public-shots.csv) · [Wider full-register shots via indexed amplitudes](wider-grid-marginals.md)

For the single-Hadamard case, the target wire has phase exponent `t` in units of π/4 and occupied neighbors of parity `p`. Its conditional probability of one is `(1 − (−1)^p cos(tπ/4))/2`. The reference keeps the preceding zero-Hadamard draw on the other 159 wires and uses the public sampler's seeded local random draw for this bit. For the 19-qubit case, a separate evaluator forms all 524,288 phase exponents from the gates and takes an integer Walsh transform in four cyclotomic coefficients. It converts the coefficients to double-precision probabilities, checks normalization, and replays the native random draws against the cumulative probabilities in the factor's wire order. Both comparisons check entire physical addresses in shot order. [Reference calculations](grid_public_shots.py) · [Native worker](grid_shot_worker.rs)

Replay from this directory with Python, NumPy, and frozen source trees for the two core versions. Each path supplied to `build` must name its `quantsim_core` crate. The measured worker SHA-256 values were `be5327de115fc608e3dcc4cc1e6b1d4999392a98fe961d143accc7a9d8ccd1a3` (before) and `455240216eda624e14f86d19e2098adf2edbeb6d52e9aca5a45a1dd508ddde5c` (after).

```sh
python3 grid_public_shots.py build /path/to/previous/quantsim_core /tmp/shots-before
python3 grid_public_shots.py build /path/to/current/quantsim_core /tmp/shots-after
python3 grid_public_shots.py run /tmp/shots-before/shots /tmp/shots-after/shots /tmp/grid-public-shots.csv
```
