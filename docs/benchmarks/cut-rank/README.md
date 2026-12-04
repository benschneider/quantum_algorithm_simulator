# Amplitudes from binary cut rank

## 2026-12-03 experiment

Consider a zero-input circuit with H on every wire, a layer of CZ and T gates, then H on every wire. A requested output is a sum over binary assignments. CZ contributes a minus sign when both endpoints are one. T contributes a power of the eighth root of unity. The final H gates contribute an address-dependent sign. The common denominator from the two H layers is exactly 2ⁿ.

Sweep the wires in a fixed order. A partial assignment influences future CZ signs only through the vector of outstanding neighbor parities. Add the coefficients of partial assignments with the same parity vector. If the crossing binary adjacency matrix has rank k, its row space contains 2ᵏ vectors, exactly the number of keys retained here, including keys whose coefficients cancel. Each key holds four signed integers in the basis 1, ω, ω², ω³ with ω⁴ = −1. The largest single table contains 2ᵏ keys. Current and next tables coexist during an update, and integer storage depends on coefficient size.

This prototype uses a linear order and streams one requested amplitude at a time. The paper develops a tree-decomposition algorithm for quadratic sums of powers and a broader circuit translation. Optimizing the decomposition, handling arbitrary intermediate H gates, and sampling require additional work. [de Colnet et al.](https://arxiv.org/abs/2605.29944) · [Exact dictionary comparison in Quantsim](../cyclotomic/README.md)

| Circuit | Wires | CZ gates | Cut rank | Peak keys | Four amplitudes, probe | Quantsim public batch |
|---|---:|---:|---:|---:|---:|---:|
| Disjoint pairs, interleaved order | 22 | 11 | 1 | 2 | 0.18–0.20 ms | 0.058–0.062 ms |
| Dense bipartite, wire order | 22 | 59–68 | 4 | 16 | 1.22–1.24 ms | 2.25–4.29 ms |
| Dense bipartite, wire order | 128 | 2,182–2,185 | 4 | 16 | 10.16–10.36 ms | Unmeasured |
| Random graph, wire order | 128 | 4,024–4,125 | 63 | Declined | Rank scan 0.63–0.70 ms | Unmeasured |

Ranges cover two seeds on the M1 Max. The Python time covers exact evaluation from a prebuilt graph. The native time includes public solver selection and batch evaluation from an authored circuit. Neither time includes reading fixture files. Rank scans, address reordering and graph extraction are outside the Python evaluation timer. A native end-to-end comparison must include those costs. The independent-pair control shows why a low cut rank alone does not select the fastest backend. [All measurements](trials.csv)

Across 96 order/fixture combinations, 74 fit the experimental cap of 1,024 keys per table. Every admitted peak matched the GF(2) rank prediction. All 256 outputs of each 8-wire circuit matched independent path enumeration exactly. The low-rank bipartite family also matched an independent Walsh sum over two four-bit labels coefficient for coefficient through 128 wires. This second oracle uses the fixture labels only for verification. The probe sees just physical graph edges. Factorized two-wire amplitudes check the matching family. For admitted cases through 22 wires, the largest absolute difference from the public Quantsim batch was 1.12 × 10⁻¹⁶. This experiment evaluates amplitudes only.

**Demo candidate.** Run the same 128-wire graph through a public amplitude lookup before and after the final H layer. Show a selected output's exact numerator, power-of-two denominator, and peak parity-table size. A shuffled high-rank control should decline within a measured memory budget. Before making a claim about new capability, measure the previous public route under that same budget, wall-clock limit, and circuit ordering.

## Replay

Run from the repository root with NumPy and the pinned Cargo dependencies available. The driver builds a release worker, uses three fresh single-worker Quantsim processes per native timing, and reports the median of three in-process exact evaluations. It exercises eight widths, three graph families, two wiring orders and two seeds.

```sh
python3 docs/benchmarks/cut-rank/probe.py /tmp/cut-rank-trials.csv
```

## Native public readout

The public batch now compiles eligible graph phases and sums only over the wires which have received a final H. It constructs the cut transitions once per batch. Eight-root coefficients use signed 128-bit integers for up to 126 summed bits and arbitrary-precision integers above that. Conversion to complex-f64 uses an exact conjugate-norm identity when the terms have opposite sign. A cut wider than 10 bits, an unsupported gate, or a cheap disconnected factor can return control to an existing route. The current implementation represents up to 128 wires. [Native implementation](../../../crates/quantsim_core/src/core/compact/cut_rank.rs) · [Public regression tests](../../../crates/quantsim_core/tests/cut_rank_readout.rs)

The 53-case comparison launched three fresh single-worker processes per revision per case. Both binaries had a 256 MiB allocation guard and a five-second deadline. The guard also checks prospective process RSS before large allocations. API timings include circuit planning and returning all four amplitudes. Peak RSS covers the whole process. The previous build completed 40 cases and the new build completed 52. Both stopped on the same high-rank 128-wire random control. A stopped row has no completed API timing. [Trial data](native-trials.csv) · [Worker identities](native-builds.csv) · [Exact numerator and public output at five steps](native-witness.csv)

| Fixture, seed 42 | Final H | Previous public ms | New public ms | Peak RSS previous / new, MiB |
|---|---:|---:|---:|---:|
| 22 wires, dense low rank | 22 | 2.254 | 0.070 | 4.41 / 2.44 |
| 22 wires, random | 22 | 39.09 | 38.19 | 29.27 / 25.89 |
| 128 wires, disjoint pairs | 128 | 0.148 | 0.155 | 2.80 / 2.78 |
| 128 wires, dense low rank | 64 | Guard | 0.196 | 131.6 at stop / 3.14 |
| 128 wires, dense low rank | 128 | Guard | 0.927 | 131.6 at stop / 3.23 |
| 128 wires, random | 128 | Guard | Guard | 131.9 at stop / 131.9 at stop |

All 35 cases selecting cut rank matched their independent reference. The maximum absolute difference was 1.52 × 10⁻¹⁷ and the maximum relative difference on nonzero outputs was 4.41 × 10⁻¹⁵. Through 22 wires the controls also included dense Qulacs evolution. A separate 16-wire regression compared ordered seeded shots from the authored grouped circuit before and after lookup. The wide memory result applies to indexed amplitudes.

## Application demo · interacting-spin return probability

Prepare 128 spins in the positive X eigenstate on every wire. Evolve them under a commuting Ising pulse with 2,210 pair couplings and local longitudinal fields on the odd spins. In units with ℏ = 1, the implemented unitary is exp(iπ ∑ nᵢnⱼ + iπ/4 ∑ nᵢ), where nᵢ = (I − Zᵢ)/2, the first sum ranges over the generated coupling edges and the second over field sites. A final X-basis measurement gives the return probability to the initial spin state at address zero. This is a designed interacting-spin model. [Return probability in quantum quenches](https://www.nature.com/articles/s41598-023-36564-9) · [Runnable example](../../../crates/quantsim_core/examples/spin_return.rs)

```sh
cargo run --release --locked --manifest-path crates/quantsim_core/Cargo.toml --example spin_return
```

| Added field pulse on spin 0 | Measurement | P(address 0) | P(address 1) |
|---|---|---:|---:|
| None | X on spins 0 and 2, Z elsewhere | 1.1754944 × 10⁻³⁸ | 0 |
| π/4 | X on spins 0 and 2, Z elsewhere | 1.0033472 × 10⁻³⁸ | 1.7214716 × 10⁻³⁹ |
| None | X on all spins | 1.5506876 × 10⁻⁷ | 0 |
| π/4 | X on all spins | 1.3235947 × 10⁻⁷ | 2.2709294 × 10⁻⁸ |

Each probability specifies the entire output string. Address one has the opposite X outcome on spin 0 and the same outcomes as address zero on all other spins. Spins 0 and 2 have identical neighbors and no local field in the baseline. Flipping both computational bits leaves every phase invariant. Their X outcomes must therefore agree. The extra field on spin 0 breaks that symmetry and opens the forbidden measurement channel. The example checks the original exact zero and verifies that the two perturbed full-X probabilities equal the original return probability times cos²(π/8) and sin²(π/8), respectively. The public batch used the existing compact solver for the partial measurement and cut rank for the full one.
