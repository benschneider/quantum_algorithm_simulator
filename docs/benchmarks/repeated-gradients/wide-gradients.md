# Wider and deeper mixed energy gradients

December 4, 2026. This sweep measures one energy and **every** independent Ry derivative as two parameter vectors change. It compares Quantsim `576f334` with `088a65e` on one Apple M1 Max worker. Each timing is the median of three fresh processes per version. Each process warms the plan once, then times two evaluations. Peak RSS is the largest whole-process peak in the three trials and includes the warm-up. Gate construction, plan discovery, startup and printing are outside the reused-plan timer.

All fixtures use seed 443 for rotations, fixed gates, local Pauli terms and logical-wire permutation. A chain round alternates physical nearest-neighbor matchings. A ladder cycles through rungs and the two alternating matchings along both legs, using seed 713 for CX direction and CX/CZ choice. Single-qubit gates, parameter vectors and observables match between the two geometries at a given width and depth. Most fixtures measure one Pauli per wire and one two-wire Pauli per rung. The single-pair control keeps just the middle rung's term. All derivatives, including those outside its support, remain present.

## Full energy and gradient

| Circuit | Qubits | Rounds | Measured terms | Current method | Previous ms | Current ms | Previous / current peak MiB |
|---|---:|---:|---:|---|---:|---:|---:|
| Brickwork | 2,048 | 2 | 3,072 | Observable cones | 1,395.325 | 5.811 | 283.47 / 9.78 |
| Brickwork | 512 | 4 | 768 | Canonical MPS | 774.497 | 779.495 | 68.41 / 69.78 |
| Brickwork | 128 | 3 | 192 | Observable cones | 11.129 | 1.116 | 5.83 / 3.09 |
| Brickwork | 128 | 4 | 192 | Canonical MPS | 55.068 | 55.411 | 9.09 / 9.59 |
| Brickwork | 128 | 4 | 1 | Observable cones | 6.911 | 0.057 | 7.62 / 2.95 |
| Brickwork | 128 | 6 | 192 | Canonical MPS | 434.337 | 434.520 | 25.19 / 24.50 |
| Brickwork | 128 | 8 | 192 | Canonical MPS | 4,213.209 | 4,195.854 | 70.58 / 68.52 |
| Ladder | 128 | 3 | 192 | Canonical MPS | 30.030 | 30.026 | 7.25 / 7.69 |
| Ladder | 128 | 4 | 192 | Canonical MPS | 61.904 | 63.295 | 11.70 / 12.09 |
| Ladder | 128 | 6 | 192 | Canonical MPS | 2,084.166 | 2,084.229 | 47.56 / 49.12 |
| Ladder | 10 | 6 | 15 | Canonical MPS | 2.337 | 2.329 | 3.09 / 3.16 |

All 22 energies and 22,136 derivatives were compared with the pre-change implementation. The maximum discrepancy was 4.00 × 10⁻¹² for energy and 1.01 × 10⁻¹² for a derivative. All eight canonical-MPS fixtures gave bit-identical outputs. Four randomly selected derivative slots per fixture were also checked by shifting the angle in the public energy evaluation, with maximum absolute discrepancy 1.63 × 10⁻¹⁴. The independent 60-digit full-register reference on the ten-wire ladder agreed within 1.79 × 10⁻¹⁵ on energy and 4.76 × 10⁻¹⁵ on every derivative.

For the first 2,048-wire parameter vector, an independent 60-digit calculation evolved each term on its conservative backward support. Its energy agreed within 7.88 × 10⁻¹⁵ and all 4,096 derivatives within 7.47 × 10⁻¹⁶. [Wide reference check](wide-gradient-reference.csv)

## Splitting the measured terms

A second experiment keeps the circuit, all terms, coefficients and parameter vectors identical. In one process it constructs multiple public plans and assigns terms round-robin. It evaluates the plans sequentially, adding their energies and every gradient component inside the timed region. The constant is included once. All plans remain resident, and their construction is excluded from reused timings. This probes the selector's aggregate work budget on three four-round cases. Splitting is explicit in this experiment.

| Circuit | Terms | Plans | Method | ms per vector | Peak MiB | Maximum gradient difference from whole plan |
|---|---:|---:|---|---:|---:|---:|
| Brickwork 128 | 192 | 1 | canonical-mps | 55.403 | 9.59 | 0.00e+00 |
| Brickwork 128 | 192 | 4 | observable-cones | 12.927 | 4.52 | 6.35e-14 |
| Brickwork 512 | 768 | 1 | canonical-mps | 778.357 | 70.36 | 0.00e+00 |
| Brickwork 512 | 768 | 4 | observable-cones | 50.072 | 10.38 | 2.05e-13 |
| Ladder 128 | 192 | 1 | canonical-mps | 63.177 | 12.23 | 0.00e+00 |
| Ladder 128 | 192 | 2 | observable-cones | 7.825 | 3.80 | 7.86e-14 |

On these three fixtures every term fits when planned in smaller batches. The 512-wire trial computes the same 768-term energy and all 2,048 derivatives 15.5 times faster while reducing peak RSS from 70.36 to 10.38 MiB. An experiment with one unsplit plan and a better estimate of full-MPS cost would distinguish the benefit of changing the selector from any benefit of batching. The deep cases above give controls for that experiment. [Other simulator workloads on this checkout](../wide-readout-check-20261204.md)

## Reproduction

From the repository root, with the dependencies of the [mixed gradient benchmark](mixed-cones.md) installed, use this command.

```sh
python3 docs/benchmarks/repeated-gradients/wide_gradient_sweep.py /tmp/qs-wide-gradients
```

[Individual timings](wide-gradient-trials.csv) · [Numerical checks](wide-gradient-checks.csv) · [Same-observable partition trials](wide-gradient-partitions.csv)
