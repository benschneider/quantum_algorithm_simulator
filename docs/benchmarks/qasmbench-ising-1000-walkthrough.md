# Budgeted wire probabilities on the 1,000-qubit Ising chain

At **180 KiB**, the editor now completes all 15 layers. The previous estimate stopped after layer 10 because it reserved space for bonds that could grow in later layers. Checking the bonds during evolution recovers the last 5,000 probabilities at the same measured peak of 168,360 bytes. [Published QASMBench gate list](https://github.com/pnnl/DM-Sim/blob/4255f1ecb0fbc350039e2df3724378fc88d43b86/qasmbench/large/ising_model_n1000/ising_model_n1000.qasm)

## December 8, 2026 · Local wire readout

At **1 KiB** the editor now recovers all 7,000 wire probabilities in steps 9–15, bringing the total to **16,000 of 16,000**. Each wire depends on at most four input spins. The editor evolves those gates with up to 512 bytes of dense solver workspace per cone. This budget covers the numerical state workspace and excludes circuit storage, cone discovery and UI memory.

| Budget | Method at steps 9–15 | Maximum absolute probability error vs published angles | Maximum vs editor-rounded angles |
|---|---|---:|---:|
| 1 KiB | Dense causal cones | 6.29 × 10⁻⁷ | 6.45 × 10⁻⁷ |
| 180 KiB | Whole-chain MPS | 2.47 × 10⁻⁸ | 1.23 × 10⁻¹⁵ |

The 578 KiB replay again matched the 180 KiB replay bit for bit. The table below records the earlier MPS-only comparison.

## Earlier editor replay

Each run checked all 1,000 wire probabilities in the initial state and after each of the 15 layers of the 10,994-gate circuit. Results below are for native macOS arm64.

| Workspace budget | Last complete layer, before → after | Known probabilities, before → after (of 16,000) | Computed by MPS, before → after | Max MPS error vs published angles, after | Max MPS error vs editor angles, after |
|---|---:|---:|---:|---:|---:|
| 1 KiB | 8 → 8 | 9,000 → 9,000 | 0 → 0 | — | — |
| 180 KiB | 10 → 15 | 11,000 → 16,000 | 2,000 → 7,000 | 2.47 × 10⁻⁸ | 1.23 × 10⁻¹⁵ |
| 578 KiB | 15 → 15 | 16,000 → 16,000 | 7,000 → 7,000 | 2.47 × 10⁻⁸ | 1.23 × 10⁻¹⁵ |

The 180 and 578 KiB runs produce bit-identical probabilities at every step. Their maximum errors also match the original full 578 KiB replay. The old 180 KiB run reached only the two MPS layers with uniform probabilities, where its maximum error was 7.78 × 10⁻¹⁶. Dense calculations of individual spins and pairs in the early layers had a maximum absolute error of 3.43 × 10⁻⁷ in both versions. In that MPS-only replay, the 1 KiB budget left all 1,000 wires unknown on the seven connected layers.

The WebAssembly editor also reached step 15 at 180 KiB. Its final readout reported all 1,000 MPS wires and a peak workspace estimate of 169 KiB.

## Workspace and measured allocation

The previous plan reserved 184,128 bytes for steps 9–10 and 591,424 bytes for steps 11–15. The new plan requests 82,240 bytes to start. As it evolves the state it checks each operation against the retained tensors and temporary workspace. Each of these seven prefixes reaches the same peak charge of 184,128 bytes (179.8 KiB).

An independent allocation counter measured the peak increase in live solver heap bytes across each prefix, including the returned probabilities on success. The baseline was taken after loading the circuit, collecting the prefix and constructing the plan. The following results apply to each of steps 9–15. Process RSS and allocator overhead were outside the measurement.

| Budget | Result | Peak workspace charge on success or next charge on refusal | Measured peak above baseline |
|---|---|---:|---:|
| 1 KiB | Refused before allocating solver state | 82,240 B | 0 B |
| 160 KiB | Stopped before a bond update | 163,968 B | 141,992 B |
| 176 KiB | Stopped before a bond update | 180,288 B | 158,312 B |
| 180 KiB | Complete | 184,128 B | 168,360 B |
| 578 KiB | Complete | 184,128 B | 168,360 B |

Across nine tested allowances (1, 100, 160, 164, 168, 172, 176, 180 and 578 KiB) all 63 runs stayed within their solver budget. The previous allocator measurement also peaked at 168,360 bytes for every completed prefix.

## Independent probability reference

Steps 1–11 preserve equal basis populations. At steps 12 and 13 each spin depends on its local phase and the phases on its two neighboring bonds. Averaging over those neighbors gives probabilities from 0.009223 to 0.683870. The second Hadamard layer restores equal populations for steps 14 and 15. Dense simulations of three six-spin sections cross-check the closed form, including both chain boundaries. The two error columns use the published decimal angles and those same angles rounded to the editor’s f32 precision.

Reproduce the public editor replay and short-chain reference checks from the project root.

```sh
cargo test --locked --offline -p quantsim_ui --lib components::large_benchmark::circuit::reference_tests -- --nocapture
```
