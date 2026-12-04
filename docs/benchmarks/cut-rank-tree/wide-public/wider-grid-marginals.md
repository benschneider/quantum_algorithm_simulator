# Whole-register shots on wider and longer grids

December 4, 2026. We expanded the 6 × 10 grid in two directions, tested a 132-qubit core at 6 × 22, and increased the total register to 192 qubits at 8 × 12. Each core is joined to every exterior wire. Its complement inverts edges within the core and retains the same exterior. Both versions of the frontier arithmetic reproduced all 28 full shots, including their order and every physical bit. All 4,736 bit decisions per build matched the independent exact threshold. Each shuffled shot recovered the logical-order bit string after reversing the permutation. [Before and after shot strings and measurements](wider-grid-marginals.csv)

| Grid core | Total qubits | Exterior wires | Largest crossing rank | Amplitude positions per build, both graphs and orders | Grid peak RSS MiB, logical / shuffled, after | Complement peak RSS MiB, logical / shuffled, after |
|---|---:|---:|---:|---:|---:|---:|
| 6 × 16 | 160 | 64 | 7 | 178,096 | 5.83 / 5.81 | 6.25 / 6.39 |
| 6 × 22 | 160 | 28 | 7 | 125,336 | 4.50 / 4.56 | 5.38 / 5.53 |
| 7 × 10 | 160 | 90 | 8 | 240,368 | 8.05 / 8.06 | 8.34 / 8.36 |
| 8 × 12 | 192 | 96 | 9 | 674,736 | 8.45 / 8.72 | 9.05 / 9.05 |

Each next-bit calculation summed both candidate branch masses through the public indexed-amplitude API. A separate integer transfer calculation checked each mass and each seeded choice. We used seeds 137 and 311 for the first three fixtures tested, and seed 137 for the additional 6 × 22 case. Both versions selected the tree route for a two-address lookup on the logical 6 × 22 grid and its complement with 132 or all 160 terminal Hadamards.

Across 1,218,536 amplitude positions per build, the largest absolute error in a conditional probability was 2.22 × 10⁻¹⁶. The largest relative error in a nonzero prefix mass was 6.66 × 10⁻¹⁶. All 2,688 native prefix processes per build completed within the 256 MiB guard. Peak worker RSS across cases was 9.08 MiB before and 9.05 MiB after, including circuit loading and amplitude calculation. The Python reference runs separately. The measurement order follows the logical grid columns in both physical layouts. These are full-distribution shots through indexed amplitudes. The standard compact-state sampler has its own preparation path. [Marginal identity and independent reference](grid-marginals.md) · [Ordinary sampling controls](grid-public-shots.md)

From this directory, run the following commands with each guarded worker. The SHA-256 digests were `1fda7868120e272c83859e2464d249edc9356844267f3a34cc2f5eacd7a3bbcb` before and `e61aecb33ad7d9092e485845b58c01c2577b0a592165a9eb57aede2fbf75c565` after. The CSV combines the three outputs for each build in this order.

```sh
python3 grid_marginals.py /tmp/wide-after/worker /tmp/grid-shots-160.csv --cases grid7x10 complement-grid7x10 grid6x16 complement-grid6x16 --seeds 137 311
python3 grid_marginals.py /tmp/wide-after/worker /tmp/grid-shots-192.csv --qubits 192 --cases grid8x12 complement-grid8x12 --seeds 137 311
python3 grid_marginals.py /tmp/wide-after/worker /tmp/grid-shots-132-core.csv --cases grid6x22 complement-grid6x22 --seeds 137
```
