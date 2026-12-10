# Exact single-wire readout beyond a dense causal cone

A wire’s probability of reading 1 is the sum of squared amplitudes for all outcomes with that bit set. In a tensor contraction we can take this sum without listing those outcomes. We keep the gates in the wire’s backward causal cone, join the circuit to its complex conjugate on the unmeasured outputs, and project the target onto 1. A local rotation on a traced output cancels its adjoint. Within the cone the order of summation can make the intermediate arrays much smaller than a full state vector.

## 53-qubit Sycamore, editor step 43

The source circuit and a one-wire output determine the network. A fixed-seed search tries 24 greedy contraction orders per output, with a 1 MiB limit on the predicted total live tensor entries (complex128) and a separate 25-million-multiplication allowance. At step 43 it found four admissible contractions among all 53 targets. Each column below is for the target's own causal cone.

| Wire | Input wires | Dense state vector | Predicted peak live tensors | P(1) |
|---:|---:|---:|---:|---:|
| q27 | 20 | 16 MiB | 14.8 KiB | 0.496742081470 |
| q28 | 25 | 512 MiB | 148.8 KiB | 0.501267281279 |
| q29 | 25 | 512 MiB | 148.8 KiB | 0.522557029304 |
| q52 | 26 | 1 GiB | 582.1 KiB | 0.498895687364 |

Changing the exchange angle of fSim(q18,q27) in step 35 by +0.19 radians changed the step-43 q27 result to **0.497669576196**, with the same contraction footprint. Dense Cirq evolution checked every accepted cone through 20 wires. For larger accepted cones a separate calculation explicitly applies the raw forward gates, inserts Z, and applies the inverse gates in reverse order. Its return amplitude gives P(1) = (1 − ⟨Z⟩)/2. This second circuit uses a different graph and search seed. [Gate-by-gate experiment and controls](observable_contraction.py) · [Individual results, plan times and contraction times](observable_contraction.json)

## Later steps and resource limits

Across 76 queries, all 23 accepted results agreed with their independent controls within 5.33 × 10⁻¹⁵ absolute error. The same test recovers q28 through step 48 and q52 through step 58, where P(1) = 0.502118044712. These are individual marginals. A sampler still needs joint or conditional probabilities. At the final step 81, q52 has a 52-wire causal cone, and the bounded tree search exceeded both the workspace and work limits. The runner declined before numerical contraction. Other orders or factorizations can have different costs.

The estimate counts input arrays and simultaneously live contraction outputs along the chosen tree. Python, planning metadata, array copies, BLAS scratch and the independent verification runs add resident memory. Peak process RSS for the entire sweep, including dense controls, was 307.9 MiB. On the four accepted step-43 wires, planning took 34–91 ms each and contraction took 1.3–8.9 ms each in this run. These research measurements are separate from the editor’s own workspace charge.

To reproduce with Cirq, NumPy and cotengra, supply the SHA-256-pinned seed-0 circuit used in the [published-circuit setup](README.md).

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  python observable_contraction.py circuit_n53_m20_s0_e0_pABCDCDAB.py
```
