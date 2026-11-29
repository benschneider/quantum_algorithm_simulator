# Fusing two packed Pauli updates

2026-11-28. Quantsim already applies two six-pivot product tables in one target pass at 32 words per bit plane. This experiment extends that path to wider rows. The production baseline there normally uses a single adaptive six- or eight-pivot table. A second control uses the candidate’s exact table construction and product selections, then applies the two nonidentity products separately. That control isolates fusion from the change of panel width.

## Upstream search

We searched the Lean sources on DeepMind’s main and discoveries branches for packed/stabilizer tableaux, Four Russians elimination, host cache lines and memory bandwidth. The main library’s [CostModel](https://github.com/google-deepmind/formal-quantum-computation/blob/489edc7039aa4cdded53724b39ea90e33d2c88b4/QuantumComputation/QuantumHoareLogic/ResourceCounting.lean) assigns costs to quantum-program primitives, with operator-specific weights for unitary operations and measurements. The discoveries include a [shared-Toffoli symplectic GF(2) circuit](https://github.com/google-deepmind/formal-quantum-computation/blob/a88de8ff65d78af564b2373088ca369dc95f6547/QuantumComputationDiscoveries/Algorithms/P450GroundEnergy/Solution/SympAnfQrom21.lean) and a [grouped symplectic lookup circuit](https://github.com/google-deepmind/formal-quantum-computation/blob/a88de8ff65d78af564b2373088ca369dc95f6547/QuantumComputationDiscoveries/Algorithms/P450GroundEnergy/Solution/HGadgetSympQrom.lean). These optimize logical gate resources. We found no host-side row-fusion kernel or calibrated cache model in the two snapshots.

## Phase and cost

For target T and right factors A and B, the two sign contributions are the parities of Z(T) AND X(A) and of (Z(T) XOR Z(A)) AND X(B). The fused kernel XORs those masks before taking parity once. The original experiment checked equivalence for every row length and phase triple in a formal model. The maintained [Rust differential checks and replay instructions](../formal-row/README.md#rust-replay) exercise both kernels against sequential bitwise multiplication.

When both products are used, the sequential schedule reads the target twice, reads two product rows, and writes the target twice. The fused schedule reads the target once, reads two product rows, and writes the target once. This is a logical access count. Hardware cache transfers, product-table construction, phase arithmetic and identity products have separate costs. The fused loop can read an identity product where the split control skips it.

## M1 Max replay

Fresh release processes consumed identical evolved tableaus with the quadratic index enabled. Timings cover the complete consuming index build, excluding circuit evolution, address generation, queries and sampling. The final replay rotated the order of all three builds. The split control skipped identity products. Exact scalar and batch queries agreed, and 2,048 exact outputs plus 64 ordered seed-53 shots per case were compared across all three builds. [Candidate patch](fusion.patch) · [Three-way measurements](comparison.csv) · [Instrumented panel-application counts](traffic.csv)

| Circuit | Qubits | Runs per build | Production (ms) | Separate updates (ms) | Fused (ms) | Fused / production |
|---|---:|---:|---:|---:|---:|---:|
| ghz | 20,480 | 5 | 19.972 | 20.334 | 20.363 | 1.02× |
| scrambled | 512 | 17 | 0.428 | 0.424 | 0.430 | 1.00× |
| scrambled | 2,048 | 13 | 10.340 | 12.258 | 10.897 | 1.05× |
| scrambled | 10,240 | 7 | 1,228.434 | 1,343.189 | 1,703.960 | 1.39× |
| scrambled | 20,480 | 3 | 9,547.013 | 10,628.167 | 13,232.702 | 1.39× |

Separate instrumented runs counted target and product accesses in the bulk panel-application loops. Other reduction stages are outside these counts.

- At 10,240 qubits, logical target passes fell from 13,054,860 to 9,709,026 (25.6%). Product-row reads changed from 13,054,860 to 17,891,943.
- At 20,480 qubits, logical target passes fell from 52,212,531 to 38,871,368 (25.6%). Product-row reads changed from 52,212,531 to 71,617,824.

The Rust fused helper also matched two sequential multiplications in 5,120 differential cases covering all 64 phase triples and 16 row lengths. The final table uses the slice-based helper with a fixed 32-word dispatch. The first prototype used indexed variable-length loops and also regressed on wide circuits. [Initial prototype timings](timings.csv)

## Pair reuse within each panel

The probe counts the high and corrected low product indices actually selected for each target. Only selections with two nonidentity products can benefit from combining a pair. Frequencies reset at every panel boundary. Coverage is the fraction of eligible selections served by the hottest 64 pairs, chosen with hindsight. Repeats count every occurrence after the first for each pair with unlimited storage. The 64-entry traffic estimate credits one saved full-row read per use and charges two reads and one write per combined row built, caching only entries with positive savings. It excludes selection, cache lookup, CPU work, locality and changes to target traffic. Its denominator is eligible pair applications, not total index traffic.

| Circuit | Qubits | Eligible selections | Repeat fraction | Best 64 coverage | Net row accesses saved per 100 eligible selections |
|---|---:|---:|---:|---:|
| scrambled | 2,048 | 315,776 | 14.8% | 12.8% | 0.16 |
| rank64 | 10,240 | 49,437 | 63.3% | 4.6% | 2.66 |
| scrambled | 10,240 | 7,929,370 | 49.4% | 5.9% | 2.29 |
| scrambled | 20,480 | 31,736,533 | 67.9% | 4.5% | 2.62 |

The 512-wire scrambled and 20,480-wire GHZ controls never entered the paired loop. On the widest scrambled state, the 64-entry table would hold 320 KiB of row payload alone. Even with advance knowledge of every selection, its limited coverage gives little reason to benchmark this cache on the previously slower fused path. [Counts including partial panels](pair-reuse.csv) · [Instrumentation patch against the fusion prototype](pair-reuse.patch)
