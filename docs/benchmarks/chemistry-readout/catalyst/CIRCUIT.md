# Ordinary gates on a changing affine sector

2026-12-05 · The [incremental Pauli state](DYNAMIC.md) now accepts ordinary circuit prefixes through [Circuit::run_pauli_sector_prefix](../../../../crates/quantsim_core/src/core/pauli_sector/circuit.rs). The public method takes a prefix length and a logical amplitude limit. It returns the compact state, its physical address map, amplitude lookup and physical-order seeded sampling. It is opt-in. Existing automatic selection is unchanged.

## What needs to touch the vector?

Write the physical address as a = o XOR Bc, where c is the compact address. Every physical wire is one affine Boolean function of c. An affine permutation a ↦ La XOR t changes the origin to Lo XOR t and the generators to LB. The same amplitudes remain in the same compact slots. When L is invertible, the rank is unchanged. X, CNOT and SWAP use this rule. We only rebuild an inverse map when a subsequent lookup or mixing operation needs elimination. A sequence of address changes can share one rebuild.

| Operation on the sector | Required work |
|---|---|
| X, CNOT, SWAP | Update origin and generators. No amplitude scan. |
| Diagonal gate | Evaluate its phase using the wires' affine functions. Rank stays fixed. |
| Y or controlled Y | Apply a source-dependent phase and update the affine address map. |
| A control fixed at zero or an opposite pair of controls | Skip the gate. |
| A control fixed at one or duplicate controls | Remove redundant conditions. |
| A target that mixes two configurations | Find the compact flip, add one bit if needed, then update each enabled pair once. |

For a controlled gate, all controls have the same value on the two members of a target pair. A fixed or duplicated control can turn a Toffoli into an affine operation. With two independent controls, the conjunction can be nonlinear. The pair update covers it exactly, expanding the sector if the target flip lies outside the span. After expansion the physical control predicates are recomputed in the new coordinates. The rank remains an upper bound. It can include empty slots and does not shrink on cancellation. A diagonal can still cost a full scan even at constant rank.

The method supports product preparations Zero, One, Plus and Minus. It accepts H, X, Y, Z, Rx, Ry, Rz, ZPow, CX, CY, CZ, SWAP, CCNOT, CCZ, CRz, CZPow and CCZPow. CRz follows the project's controlled phase convention diag(1,1,1,exp(iθ)). Rotation parameters are the authored f32 values evaluated with f64 trigonometry. Other implementations may widen coefficients originally computed in f32. Their numerical results need not be bitwise equal. Shared validation rejects invalid wires, overlaps in a column, explicit matrices and explicit input vectors. The path also checks parameter counts and rejects unsupported gates at their original step. It makes no approximation to fit a budget.

## Matched public queries

Each timing includes validation, planning, evolution and 256 complex amplitude queries on an 18-wire circuit. Half of the addresses are drawn from the Qulacs output distribution and half uniformly from the full register. Both routes receive the same list, including repeats. Workers are separate native release processes. The automatic route calls amplitudes_prefix, and the explicit route constructs a sector state and queries it. The timers exclude loading and serialization. Peak RSS includes the process and loading. Results are medians over three seeds and three shuffled repetitions per seed on macOS arm64. Thread limits were set to one in the environment. This compares two Quantsim routes, with Qulacs used for correctness only.

| Circuit | Final rank | Auto ms | Sector ms | Auto MiB | Sector MiB |
|---|---:|---:|---:|---:|---:|
| Six initial rotations and affine/phase gates | 6 | 38.28 | 0.078 | 7.77 | 2.55 |
| Twelve initial rotations and affine/phase gates | 12 | 32.82 | 0.690 | 10.30 | 2.69 |
| Six initial rotations and eight late mixing gates | 12–14 | 39.65 | 0.148 | 7.77 | 2.78 |
| Full initial rank and affine/phase gates | 18 | 22.96 | 38.96 | 10.81 | 8.64 |
| Full rank and mixed gates | 18 | 23.64 | 54.55 | 11.12 | 8.69 |
| Full rank with H, CX and ZPow | 18 | 1.09 | 32.74 | 3.69 | 8.64 |

Initial rotations and fanout occupy 18 steps in total. The body has 192 random gates. The late case adds eight gates which may increase rank. The small case benefits from 64 amplitudes and the late case spends most gates at rank six. The phase control is well served by existing compact or block readout. These families give a concrete reason to keep the current selector while we investigate a broader rule. A possible next experiment is to defer phases and reversible address operations in a terminal section until the actual queries arrive. This could benefit full-rank circuits with few requested amplitudes.

## Verification

[Full state checks](circuit_checks.csv) compare every prefix on 8 and 12 wires and final states on 18 wires across six families and three seeds. All 2,730 comparisons agree with Qulacs 0.6.14 to within 2.34e−15 in Euclidean norm, with no global phase adjustment. In all 54 cases the native sampler's 4,096 outputs match a full CDF computed from Qulacs probabilities with the same uniforms. Qulacs' internal RNG is outside the test. The [timing panel](circuit_sector.csv) also checks every queried value. The worst maximum-component error was 4.16e−8 for automatic and 3.38e−16 for sector. This includes differing coefficient precision. Rust integration tests compare every supported gate with grouped evolution, validate fixed/equal/opposite controls on 257 wires, check basis changes followed by Pauli rotations and require errors at invalid operations.

## Reproduction

Use the environment in [WATER.md](WATER.md) for the build. Run from this directory.

```sh
tmp=$(mktemp -d)
python -c 'from water_cycle import build,Path,HERE,sys; build(Path(sys.argv[1]),HERE/"circuit_worker.rs",extra_crates=("libc","rand","serde_json"))' "$tmp"
q=../../../../target/qulacs-venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 RAYON_NUM_THREADS=1
$q circuit_sector.py "$tmp/worker" > circuit_sector.csv 2> circuit_checks.csv
$q circuit_cross.py "$tmp/worker" > circuit_cross.csv
python summarize_circuit.py
```

The worker uses text fixtures, a native Unix RSS measurement and a trace protocol shared with the earlier incremental test. Its trace format uses 64-bit physical addresses. The public state supports wider addresses. The automatic solver's native worker pool may apply its own worker policy. Results compare the public routes with the same environment settings.

## Fresh-seed crossover

The [crossover panel](circuit_cross.csv) varies the number of independent initial rotations while keeping the physical width, query count and gate count matched within each width. Remaining initial steps are CNOT fanout. Each circuit then has 192 mixed affine and phase operations. Seeds 901–903 and three repetitions per case. Each query is checked against Qulacs. The ratios below divide median automatic time by median sector time. Values above one favor the sector method.

| Physical wires | No bit saved | One bit saved | Two bits saved | Four bits saved |
|---|---:|---:|---:|---:|
| 16 | 0.69× | 1.58× | 3.12× | 13.89× |
| 18 | 0.63× | 1.39× | 3.16× | 14.57× |
| 20 | 0.68× | 1.37× | 3.05× | 15.60× |

One bit is the crossover for these cell medians. This does not establish a rule for arbitrary circuits. The time spent at each rank, the number of phases requiring scans, the query count and the competing solver matter. The circuit family here has a product prefix followed by gates with one nonzero entry per matrix row and column. Each requested final amplitude therefore depends on one prefix address and one accumulated phase. The existing terminal remap handles X, SWAP and CX. A broader phase-aware terminal readout is worth testing before setting any rank-based dispatch threshold.

The [phase-aware terminal lookup experiment](MONOMIAL.md) tests this rule and its batch-size dependence.
