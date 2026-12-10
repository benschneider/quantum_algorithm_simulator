# Solver selection and measured crossovers

## Editor dispatch

A structural scan classifies the requested prefix. For a speculative MPS trial the planner also checks whether gates on definite input bits could actually join enough wires to justify the trial. A `ProductOrGrouped` plan tests state-dependent separability during execution and can retry with grouped statevectors. Widths below apply to the editor. [Dispatcher](../../crates/quantsim_ui/src/handlers/simulation_handler.rs) · [Compact solver order](../../crates/quantsim_core/src/core/compact.rs)

The [gate-dominant sweep](gate-dominance/README.md) compares direct and equivalent gate encodings on connected and partitioned 100-wire circuits.

| Solver | Editor wires | Priority | Eligible circuit or state |
|---|---:|---|---|
| Grouped evolution, full statevector readout | 20–21, native | Before dense | Rx/Ry/CX on a product preparation, at least as many gates as wires, estimated grouped work below 1/16 of dense work. Multiple workers can export independent basis addresses in parallel. [Editor benchmark](dense-crossover/README.md#parallel-grouped-export-in-the-native-editor) |
| Uniform phase/CX prefix | 1–21 | Inside dense readout | Zero input, then H on every wire. Complete columns of CX, T, S, Z, T† or controlled phases of ±π/2 use a phase index. When the index covers the selected prefix and costs less than a full readout, Full Run can keep it for table and waveform lookups. Small tables and experiment observables use the explicit vector. A later mixing gate materializes the indexed prefix for the handoff. [Recognizer and handoff](../../crates/quantsim_core/src/core/circuit/phase.rs) |
| Dense statevector | ≤21 | Default | General dense evolution. [Width limit](../../crates/quantsim_ui/src/state/circuit_state.rs) |
| Packed tableau | ≥22 | 1 | Supported Clifford gates and preparations |
| Product | ≥22 | 2 | Wires stay separable throughout the prefix |
| Paired-site MPS | ≥22 | 3 | Zero-input H/CX Bell pairs cover all wires. Same-leg CZPow edges form one path, one edge per neighboring pair. Local ZPow allowed. [Recognizer](../../crates/quantsim_core/src/core/paired_site.rs) |
| Paired-site MPS, local interactions | ≥22 | 3 | Product preparations and built-in gates on one site or two adjacent sites. The planner compares estimated storage and can try MPS using measured bond dimensions. Even-width signed phase chains with a final H on every odd wire use two-weight basis readout in MPS draw order. Sampling scans below 64 pair visits per batch and uses a shared cumulative-probability table from 64 visits (pairs × shots). [Readout benchmark](entropy-budget/alternating-readout.md) · [Cost model](../../crates/quantsim_core/src/core/paired_site/linear.rs) |
| Grouped phase factor | ≥22 | 4 | One connected group of ≥17 flat signed wires with CZPow exponents ±½. Supports cycles and accumulated edge phases. Conditional readout accepts one final H from 28 active wires, or two to four final H gates on distinct active wires from 17. On a star, five distinct targets use the hub split. Six or more distinct leaf targets use conditional products when the hub has no terminal H. Non-star factors with five or more independent H targets qualify if their target–control graph is a forest, contains one cycle, or contains two cycles broken by fixing one exterior control. At 17–53 active wires a bounded probability diagram replays grouped rounding with one draw per shot. Amplitude queries preserve the dense component scale through 27 active wires and use the normalized phase coefficient from 28 onward. Above 53, the sampler draws the exterior bits and then the conditional target bits. [Measured crossover](entropy-budget/narrow-cycle-readout.md) · [Normalized readout](entropy-budget/grouped-normalization.md) · [Forest](entropy-budget/tree-readout.md) · [Single cycle](entropy-budget/single-cycle-readout.md) · [Two cycles](entropy-budget/shared-cycle-readout.md). Terminal H gates on disconnected wires act on their individual factors. [Phase graphs](qdd-order/phase-graph.md) · [Terminal H benchmarks](entropy-budget/terminal-layer.md) · [Leaf sweep](entropy-budget/leaf-sweep.md) |
| Clifford prefix with phases and optional one-wire readout | ≥22 in editor | Before general grouped evolution, after eligible product, paired-site and specialized phase cases | Complete Clifford columns before the first non-Clifford gate can join a factor whose dense storage reaches both 1 MiB and the estimated storage of two packed tableaus plus the stored phases. A costly join in the diagonal suffix can also admit this route, including a product preparation followed by fractional controlled phases. Zero-exchange fSim is diagonal. The terminal sequence supports Z, S, Rz, ZPow, CZ, CRz, CZPow, CCZ and CCZPow. Diagonal gates preserve the prefix probabilities and its seeded shots. Built-in gates on one final readout wire compose into a single 2×2 matrix. Each output amplitude combines its two input amplitudes. The target marginal and joint shots include their interference. The planner allows up to eight other wires appearing in diagonal gates that touch the readout wire. A one-wire rotation also works with an empty phase list. If the authored suffix does not fit, the planner can move supported Clifford gates back into the prefix when all their operands are disjoint from the gates they cross. Remaining multiwire gates touching the mixed wire still require another solver. [Gate-order benchmark](terminal-basis/commuting-order.md) · [Editor benchmark](terminal-basis/README.md) · [Implementation](../../crates/quantsim_core/src/core/stabilizer/diagonal.rs) |
| Product preparation with phases and basis permutations | ≥22 | When the compact planner selects Grouped | The editor can retain an amplitude index when it proves that the basis probabilities still factor across wires. Full Run, the walkthrough and the RAM estimate use the same decision. For supported terminal Hadamards it combines the contributing amplitudes before calculating probabilities. [Readout implementation](../../crates/quantsim_core/src/core/compact/monomial/readout.rs) · [Two-H experiment](README.md#two-final-hadamards-on-152-wires) |
| MPS with graph-selected strips | 28–64 | Before a potential dense join of ≥28 wires | Group up to eight interacting wires per site. Verify that every two-wire gate stays within one site or touches adjacent sites, and that each boundary fits rank 32. Search up to 4,096 built-in gates and admit at most 128 MiB of estimated replay and conversion workspace. [Grid edit sweep](sycamore-sampling/native_grid_routes.md) |
| Grouped statevectors | ≥22 | 4 | Supported gates on independent factors. A joined factor of k wires needs 2ᵏ amplitudes. [Executor](../../crates/quantsim_core/src/core/grouped.rs) |

The planner examines the gates through the requested step. For a shuffled chain or ring it can infer a wire order from the interacting pairs. For harder connected circuits it tries several traversals and uses dynamic programming to choose strip boundaries. Frequent gates and gates that can carry more independent terms across a cut increase its cost. The selected route has to pass the storage checks. The search covers a bounded set of layouts. Queries for specific amplitudes can still use a cheaper contraction. [Shuffled chains and rings](shuffled-route-edits.md) · [Full versus indexed grid readout](sycamore-sampling/native_grid_routes.md)

### What the RAM estimate counts

**Est. simulation RAM** follows the editor’s plan for the full circuit. It includes major working buffers, the Results data to be built and the previous readout retained during replacement. For a **Grouped state**, the model allows dense factors to coexist during a join or split. For **paired-site MPS**, it counts site tensors, factorization scratch and any admitted grouped retry. A **phase and permutation index** stores the product input, reversible gates, phases and any conditional table for the final Hadamards. The waveform queries that index by address. In **Budgeted walkthrough**, the displayed charge covers the numerical workspace for the selected step and groups can reuse that space. [Estimator](../../crates/quantsim_ui/src/state/memory_estimate.rs) · [Walkthrough](../../crates/quantsim_ui/src/handlers/simulation_handler/budget_walkthrough.rs)

**ProjectedPhase** serves requests for a batch of specific basis addresses. It allocates the requested factor entries and a few extra entries used to check possible splits. The initial complex arrays have an 8 MiB cap. The Full Run toolbar prices the representation used for the editor readout. [Projected-phase batch measurements](dense-crossover/projected-phase.md)

### Which mixed circuits stay compact?

| Gate pattern | What the solver checks |
|---|---|
| Arbitrary finite controlled-phase angles and long-range CX or Toffoli | Starting from independent wires, a fixed control can make a gate inert, and flipping an untouched plus-state target leaves it unchanged. Even when phases entangle the state, a controlled bit flip on an independent unbiased target preserves the joint measurement distribution. The index retains phases for amplitude lookup. |
| One or two final H gates on distinct wires | After simplifying the reversible gates, the remaining index actions must be diagonal. The planner combines the phases touching either H wire, with at most eight other varying wires in those phases. [Two-H check](README.md#two-final-hadamards-on-152-wires) |
| Many final H gates on leaves of a signed phase star | The grouped leaf sweep conditions each leaf on the shared hub. This separate rule exploits the star even when many leaves change basis. [Leaf sweep](entropy-budget/leaf-sweep.md) |
| Mixed Rx/Ry rotations with entangling gates | Independent portions can stay in product or grouped factors. Paired-site MPS is a candidate for local gates when its predicted or observed bond sizes fit. [Local MPS rules and tests](../../crates/quantsim_core/tests/local_mps_routing.rs) |

Native grouped execution uses in-place double-precision amplitude-pair updates for Rx, Ry and CX once an **actual factor** reaches 16 wires. At 18 factor wires and four or more native workers, grouped normalization uses parallel blocks that reproduce the sequential f64 sum. The separability check keeps its pivot tie rule. A 22-wire circuit that only forms two-wire factors stays on the small-factor path. [Native grouped benchmark](dense-crossover/README.md#native-grouped-updates-at-22-qubits)

The planner tracks connected wire groups and a rank bound at each cut. A crossing gate can multiply that bound by its operator Schmidt rank. The storage estimate includes idle sites and the unused leg of an odd-width register. SWAP exchanges group membership. The planner selects MPS directly when the estimated maximum bond is at most 64 and its tensors need at most one quarter of the largest predicted dense factor.

When the static estimate misses those criteria, the planner refines the grouped storage estimate using definite computational-basis bits. SWAP moves the bit and group labels. A zero control can rule out a join. This check stops when a group could reach 16 wires and supply the fourfold initial storage advantage. If the bound stays below the crossover, grouped execution proceeds directly. Otherwise the planner can try MPS from the product preparation. The initial tensors must fit both the fourfold storage margin and a 256 MiB retained-tensor budget. After each crossing gate the executor checks the actual bond and retained storage. If the bond exceeds 64 or storage exceeds the trial budget, it discards the trial and replays the prefix with grouped statevectors. The retry permits up to 2 GiB of concurrent dense factor buffers on native builds and 256 MiB on WebAssembly. Callers can set a lower limit in bytes with `run_compact_prefix_with_budget`, or limit explicit grouped evolution with `run_grouped_prefix_with_budget`. The limit covers concurrently allocated dense grouped amplitude buffers during evolution. The editor’s RAM estimate also includes other buffers. If a fresh join exceeds the limit, a participating factor can [reuse capacity retained by an in-place split](dense-crossover/rejoin-capacity.md). A join that still needs more space stops at the authored gate. With no supplied limit, direct grouped execution uses the host allocation policy. Neither MPS route imposes a Schmidt truncation cap. Product simulation still takes priority when it succeeds. Sampling is reproducible within a backend for a fixed seed. A purely diagonal suffix inherits the Clifford prefix’s random stream. A final basis change also draws the output on the affected wire, conditional on the other measured bits. Explicit grouped evolution retains the grouped sampler’s seed order.

For a 32-wire chain initialized in `Plus`, eight nearest-neighbor controlled-phase sweeps retain a maximum bond of 2 and 3,840 bytes of tensors. The gates on each edge commute and their phases add, so further sweeps can raise the structural bound while leaving the actual bond unchanged. The regression tests also cover a two-branch CX/Rz chain with interleaved rotations. [Amplitude and routing checks](../../crates/quantsim_core/tests/local_mps_routing.rs)

The 24-qubit Ising adaptation took 0.180 ms and 2.31 MiB peak process RSS through automatic dispatch, including 256 complex-amplitude queries. The previous automatic grouped route took 6.37 s and 343.8 MiB. On the published 420-qubit circuit, planning, evolution and 1,679 local observable readouts took 1.80 ms and 3.72 MiB. Times and memory are medians of three native release processes per width. [Automatic routing trials](ising-selector.csv) · [Previous comparison](ising-24-simulator-comparison.csv)

**Dense QFT shortcut.** A complete canonical full-register forward QFT, including output swaps, uses an FFT when per-step snapshots are off. Partial or edited blocks run gate by gate. [Matcher](../../crates/quantsim_core/src/core/circuit/fourier.rs)

## Indexed amplitudes after a terminal basis permutation

For known batches, [projected phase evaluation](dense-crossover/projected-phase.md) can use selected entries of grouped factors for CZ, CCZ, their powers, ZPow or CRz. [Preparation ends separately on each wire](dense-crossover/local-phase.md) at its first interaction with another varying operand. Earlier single-wire gates can be interleaved with phases on other wires. Fixed inputs reduce phases using the same certificates as grouped evolution. A subsequent H on an already joined wire declines this route. It checks a two-column witness per wire after each multi-wire phase. If the first check fails and the wire has another interaction, it can retry once with [alternative columns in the same storage](dense-crossover/alternate-phase.md). If the block solver declines, a further [real-row check](dense-crossover/real-rows.md) can rule out a common rounded multiplier in either direction. A possible split after these checks returns control to the ordinary planner. Admission requires 9–128 register wires, a projected array smaller than the largest prospective dense factor and at most 8 MiB of initial complex slots. This route reports `ProjectedPhase` after terminal address remapping. It leaves sampling and full-state preparation unchanged.

For repeated basis-address lookups, prepare one readout at the desired column. Complete trailing columns of built-in X, SWAP and CX gates permute basis addresses. The readout applies their inverses to the requested address in reverse circuit order and selects a solver for the remaining prefix. This preserves the complex phase. Use the full authored circuit for shots: changing the sampling representation can change the ordered sequence for a fixed seed.

```rust
use quantsim_core::circuit::Circuit;
use quantsim_core::types::{Gate, Operation};

let mut c = Circuit::new(3);
for (gate, wires) in [
    (Gate::H, vec![0]), (Gate::SqrtZ, vec![0]), (Gate::CX, vec![0, 2]),
    (Gate::SWAP, vec![2, 1]), (Gate::X, vec![0]),
] {
    c.steps.push(vec![Operation::new(gate, wires, vec![])]);
}
let view = c.prepare_amplitude_prefix(c.steps.len()).unwrap();
assert_eq!(view.source_depth(), 2);
let z = view.amplitude(0b010).unwrap();
assert!(z.re.abs() < 1e-12 && (z.im - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12);

// With the addresses available together, let the planner share contractions.
let addresses = [2u8.into(), 1u8.into(), 2u8.into()];
let batch = c.amplitudes_prefix(c.steps.len(), &addresses).unwrap();
assert_eq!(batch.amplitudes(), &[z, view.amplitude(1).unwrap(), z]);
```

For a known batch, `Circuit::amplitudes_prefix` returns physical amplitudes in query order and exposes the selected method through `batch.method()`. On mixed circuits routed toward grouped evolution, the native planner compares the cost of contracting local tensors with the cost of sweeping the participating factors. It counts how many distinct projected addresses need each tensor, including reuse between different addresses. The planner admits up to 128 wires, 4,096 addresses and 1,024 tensor leaves. Wider registers, unsupported gates and batches outside the planning limits use the existing readout. Use `prepare_amplitude_prefix` for a stream of future queries or scaled amplitudes. [Native batch timing and correctness](mixed-boundary/native-block.md)

For explicit statevector inputs, amplitude preparation retains the output reversal of a complete canonical QFT so dense execution can fuse the transform. Between two such transforms, diagonal one-wire gates on a band of up to five adjacent bit positions define at most 32 equal intervals per frequency period. Repetition makes some Fourier coefficients exactly zero. For short periods the planner can gather just the contributing inputs for each output, including on dense input states. It also prices summation over sparse inputs and can use two FFTs for larger requests. [Derivation](structured-contractions/README.md) · [Internal-band benchmarks](fourier-sensitivity/README.md)

For indexed graph-phase amplitudes on 16–128 wires, a grouped candidate can use cut-rank evaluation before block contraction. The readout compiles supported wire-local preparations, Hadamards, CZ and integral eighth-root phases. It substitutes fixed output bits and measures cut rank in wire order. If a cut exceeds ten bits, the planner partitions the free wires by connectivity in the graph and its complement, then prices the inferred order with the same limit. Admission requires a connected component of at least 16 wires and estimated work competitive with the dense factor. Exact integer sums are converted to complex-f64 at the public boundary. [Implementation](../../crates/quantsim_core/src/core/compact/cut_rank.rs) · [Shuffle and memory controls](cut-rank-tree/native/README.md) · [Spin demo](cut-rank/README.md)

On 129–2,048 wires, the graph-phase planner fixes output bits and recursively splits the remaining graph into disconnected or fully joined groups. Every group passes two parity sums to its parent. A group that cannot split further can enumerate its own assignments on up to ten wires. Larger query batches can prepare a local Walsh–Hadamard table once and retrieve both parity sums for each address. The planner charges for table construction, participating wires and packed address masks, caps recursion at 64 levels and compares total work with the ordinary route. Repeated signed subtrees can share the same exact contraction within an address. For a larger unresolved group, the planner can sweep its edges or its missing edges and retain only the wires that still have neighbors ahead. Admission budgets both rolling tables at the largest live boundary within 8 MiB of scratch. If the first low-degree starting wire exceeds the budget, or its average layer table has more assignments than the region has wires, the planner tries up to three further low-degree starts and keeps the narrowest eligible frontier within 1/32 (3.125%) of the least estimated contraction work. At equal peak width, the cheaper order wins. The selected plan must fit the remaining work budget. Each coefficient sums at most 2^m signed paths in an m-wire region. It uses 128, 256 or 512 signed bits inline through 126, 254 or 510 region wires respectively, then arbitrary-precision integers. [Precision and rectangular grid sweep](cut-rank-tree/wide-public/grid-widths.md) Two masks per layer specify how assignments and signs transfer. Total parity supplies the extra sign when sweeping missing edges. [Traversal and scratch comparison](cut-rank-tree/wide-public/frontier-allowance.md) · [Earlier memory rule and controls](cut-rank-tree/wide-public/adaptive-frontier.md) · [Operating range and memory controls](cut-rank-tree/wide-public/README.md) · [Mixed-gate handoff](cut-rank-tree/README.md#general-circuit-handoff--december-4-2026)

Across both graph representations (16–2,048 register wires), a batch can build one exact Walsh–Hadamard transform over at most 18 free variables. The four-integer table occupies up to 4 MiB, regardless of spectator count. Fixed output bits change the sign pattern and global phase at lookup. The measured batch rule requires at least 32 requests and at least one per 256 table entries. On narrower registers a cheaper linear cut sweep still takes priority. If the structural contraction declines, even a single query can use the transform when setup and lookup cost less than the estimated gate-by-gate grouped sweeps. [Public timing, accuracy and memory comparison](cut-rank-tree/wide-public/batch-transform.md)

For reversible X, SWAP, CX and Toffoli gates between supported Hadamard preparations and readouts, the batch selector can evaluate 64 assignments per machine word. It can sweep forward over the free input bits or backward from the outputs through the inverse permutation. A computational-basis readout has a single preimage per output. Queries with identical fixed output bits can share a backward sweep. The chosen direction enumerates up to 18 free bits on circuits through 128 wires, and the selector compares that work with the estimated number of amplitude visits during grouped evolution. A computational-basis permutation preserves an all-plus product on its operands, so those operands can keep their existing product/grouped route. Small disjoint factors keep their grouped readout. [Implementation](../../crates/quantsim_core/src/core/compact/predicate.rs) · [Exact signs, seeded shots and fallback controls](algebraic-preprocessing/README.md)

For general paired-site MPS, circuit and prepared amplitude batches share contractions from either end of the chain. The selector samples remapped addresses within lookup windows, estimates distinct contractions weighted by local bond dimensions, and uses one direction throughout the batch. This preserves duplicate values across windows. Reversing the contraction can change floating-point rounding. [Direction selection, timings and accuracy](mixed-boundary/mps-direction/README.md)

For a batch with a large contraction, native blocks can evaluate independent groups of addresses in parallel while sharing cached tensors. The worker count and estimated live tensor storage bound the number of groups in flight. If only one group fits, workers can tile a single contraction. [Worker scaling and memory](mixed-boundary/native-block-workers/query-groups/README.md)

Blocks contracts CNOTs with definite input eigenstates before searching and prices each streamed intermediate by its [distinct requested keys](mixed-boundary/projection-counts.md). The [order search](dense-crossover/order-search.md) can reuse a structural rejection on the same thread if the ordered network and batch size class match and the previous search covered every order required. Each stage can also [reuse a scored decision](mixed-boundary/repeated-blocks.md) for the same ordered network, planning budget, batch length and distinct patterns on varying output bits. Numerical tensors are rebuilt. The last scored decision per stage is limited to 96 KiB of retained array payload per calling thread. If completed orders lose on cost, a [backward scan of requested output bits](mixed-boundary/output-boundary.md) can move row-sparse gates into address and phase updates. A smaller network gets twelve additional orders under the same memory limits. If these also lose, it can [spend the remaining planning allowance](mixed-boundary/search-budget.md) on up to 96 reduced orders in total, charging both searches against 2% of the estimated execution cost at 1 μs per leaf per order. This retains the earlier allowance of 4% at 2 μs. If completed orders still lose, [an internal bit fixed by tensor support](mixed-boundary/pinned-axes.md) can remove an edge. The final search has no minimum and charges all passes against 4% at 1 μs per leaf per order. [Fully shuffled circuits](mixed-boundary/native-block-workers/shuffled-orders/README.md)

For a batch of two or more addresses, the block solver can propagate signed Pauli symmetries and derive parity checks on the output bits. It returns exact zeros for addresses that fail any check and contracts the surviving addresses in caller order. If the smaller contraction declines, the planner retries the original batch. This runs after the existing block cost and gate eligibility checks. [Measured cases](cyclotomic/phase-counting.md#native-batched-amplitude-lookup)

For a **single output amplitude**, if the block search finds no order within its workspace, the planner can project that output and search up to 48 graph partitions. It may fix up to eight internal binary indices and sum the resulting slices sequentially, using the same contraction tree each time. When ranking trees, it credits the work saved by holding one subtree result across slices with matching inputs. After the cuts reduce the tensor dimensions, it revisits the winning tree. It can reorder up to ten adjoining subtrees around an expensive multiplication and keeps a change when the complete sum costs less and still fits. It checks the 64 MiB live-buffer estimate and prices the complete sum against the grouped alternative, with a ceiling of 20 billion modeled cost units. Trials are reduced for large graphs or small work allowances. [Native sliced readout and measured process memory](sycamore-sampling/README.md#native-sliced-fallback)

## Check a planned route against the returned state

The [boundary sweep](solver-boundaries/README.md) measures changed routes, repeated stepping and forced replay. The [mixed-circuit comparison](mixed-boundary/README.md) checks the cases against Qulacs. [Publication review and follow-up experiments](solver-research.md)

The [solver-contracts workflow](../../.github/workflows/solver-contracts.yml) executes this example and the core tests. It prepares the same 24-wire GHZ state in two wire layouts and checks the selected representation before T, after a basis change, and after another entangling gate.

```rust
use quantsim_core::circuit::Circuit;
use quantsim_core::core::compact::{CompactMethod, CompactState};
use quantsim_core::types::{Gate, Operation};

for fanout in [false, true] {
    let mut circuit = Circuit::new(24);
    circuit.steps.push(vec![Operation::new(Gate::H, vec![0], vec![])]);
    for target in 1..24 {
        let control = if fanout { 0 } else { target - 1 };
        circuit.steps.push(vec![Operation::new(Gate::CX, vec![control, target], vec![])]);
    }
    let before_t = circuit.steps.len();
    circuit.steps.push(vec![Operation::new(Gate::ZPow, vec![23], vec![0.25])]);
    let after_t = circuit.steps.len();
    circuit.steps.push(vec![Operation::new(Gate::H, vec![23], vec![])]);
    circuit.steps.push(vec![Operation::new(Gate::CX, vec![23, 0], vec![])]);

    assert_eq!(circuit.plan_compact_prefix(before_t).unwrap().method(), CompactMethod::Stabilizer);
    let plan = circuit.plan_compact_prefix(after_t).unwrap();
    if fanout {
        assert_eq!(plan.method(), CompactMethod::CliffordDiagonal);
        assert!(matches!(plan.execute().unwrap(), CompactState::CliffordDiagonal(_)));
        // The compact readout needs no dense grouped buffers.
        let (_, basis) = circuit.run_compact_prefix_with_budget(after_t + 1, Some(0)).unwrap();
        assert!(matches!(basis, CompactState::CliffordDiagonal(s) if s.has_terminal_basis_change()));
        let handoff = circuit.plan_compact_prefix(after_t + 2).unwrap();
        assert_ne!(handoff.method(), CompactMethod::CliffordDiagonal);
        // Replay from the beginning needs its first dense group at the first CX.
        let error = handoff.execute_with_budget(Some(0)).err().unwrap();
        assert_eq!((error.step, error.op_index), (1, 0));
    } else {
        assert_eq!(plan.method(), CompactMethod::PairedSite);
        assert!(matches!(plan.execute().unwrap(), CompactState::PairedSite(_)));
    }
}
```

## Stabilizer indexing

*n* = wires, *r* = X-generator rank, *d* = *n − r*. Support contains 2ʳ basis states.

| Stage | Method | Operating range | Additional condition |
|---|---|---|---|
| Build | Sparse columns | n < 64, or sparse sample | At n ≥ 64, switch to packed rows if any of three sampled X columns has ≥ ⌊n/8⌋ set bits. [Builder](../../crates/quantsim_core/src/core/stabilizer/tableau/index.rs) |
| Forward elimination | Scalar | n < 256 or <128 rows remain | Packed-row path |
| Forward elimination | Panels | n ≥ 256 and ≥128 rows remain | 6 pivots below 512 rows, 8 from 512. Exactly 32 words per plane uses paired 6-pivot panels. [Panel rules](../../crates/quantsim_core/src/core/stabilizer/tableau/index/rows/panels.rs) |
| Panel updates | Four native workers | >32 words/plane and ≥512 target rows | Quadratic-index feature. Shared pool for both passes, sequential pivots. WebAssembly stays sequential. [Pool](../../crates/quantsim_core/src/core/stabilizer/tableau/index/rows.rs) |
| Index | Packed translations | d > 8 | Also used at any deficit with the quadratic-index feature off |
| Index | Reduced quadratic | d = 0–8, feature on | WebAssembly at all eligible widths. Native below the blocked thresholds. [Selector](../../crates/quantsim_core/src/core/stabilizer/tableau/index/rows.rs) |
| Index | Blocked quadratic | **n ≥ 8,192 at d = 0** or **n ≥ 4,096 at d = 1–8** | Native, feature on. Converts to reduced on a subsequent lookup once cumulative supported-query solve time reaches forward-elimination time. [Conversion](../../crates/quantsim_core/src/core/stabilizer/tableau/packed_lookup/quadratic/blocked.rs) |
| Lookup | Direct singleton | r = 0 | One supported basis state. [Readout](../../crates/quantsim_core/src/core/stabilizer/tableau/amplitudes.rs) |
| Quadratic lookup | Four Russians batch | ≥256 addresses | ≥5 of 8 sampled addresses are in range with ≥ ⌊n/4⌋ set bits each. Otherwise use scalar lookup. [Selector](../../crates/quantsim_core/src/core/stabilizer/tableau/packed_lookup/quadratic/batch.rs) |

## Measured crossovers

**Circuit evolution.** Native benchmarks select the backend explicitly. Times are median milliseconds for the specified layout and depth. [Crossing-pair trials](qdd-crossing.csv) · [Encoded-chain trials](qdd-depth.csv)

| Circuit / wire order | Wires | Layers | MPS ms | QDD ms | Grouped ms | Fastest at tested depths |
|---|---:|---:|---:|---:|---:|---|
| Crossing pairs | 20 | 9 | 5,321.84 | **10.12** | 556.94 | MPS at 1, 2, 4. QDD at 3 and 5–9. |
| Same pairs kept adjacent | 20 | 9 | 77.17 | **3.09** | 551.81 | MPS at 1. QDD at 3, 5, 7, 9. |
| Connected encoded chain | 22 | 8 | **15.62** | 178.78 | 5,750.93 | MPS at 1, 2, 4, 8. |

**MPS readout and VQE.** The Ising example plans the requested outputs once per solve. `auto` uses batched windows for the energy and gradient from seven wires. `auto-state` runs the same optimizer and prepares the global paired MPS once at the converged angle. Callers that need a global state at every angle can request it from the full-chain plan. On the full-chain path, 64 wires is the conservative threshold for factored reverse CZ based on the 8- and 64-wire trials. Both modes reuse the plan across parameter changes. [Planner](../../crates/quantsim_core/examples/vqe_energy_probe/plan.rs) · [Plan API](../../crates/quantsim_core/src/core/paired_site/expectations.rs) · [Window and CZ trials](vqe-windows.csv)

For a paired-site MPS, `estimate_subsystem_purity` accepts any subset of logical wires and a seeded pair count. Its confidence bound can rule out a proposed bond rank across that cut. This diagnostic runs on request. [Cut readout and examples](sycamore-sampling/second_change.md)

For repeated shot batches from one paired-site MPS, `prepare_sampler()` reuses canonical tensors across seeds. The general sampler contracts the four outcomes of a site together. The exact Ising optimizer uses a different shortcut. It builds the first layer and its derivative from a product state, then contracts only the wires that can affect each batch of observables. A sampled Ising energy can reuse one sampler per angle and measurement basis. [Sampler preparation](mps-repeated-sampling.md) · [Four-outcome contraction](mps-conditional-sampling.md) · [Product first layer](vqe-first-layer.md) · [Per-layer windows](vqe-window-cones.md) · [Sampled versus exact energies](vqe-shot-batches.md)

| Operation | Wires | Workload | Baseline | Alternative | Speedup |
|---|---:|---|---:|---:|---:|
| Energy readout | 64 | 1 term | Per-term 0.239 ms | Plan 0.247 ms | 0.97× |
| Energy readout | 8 | 15 terms | Per-term 0.107 ms | Plan 0.050 ms | 2.13× |
| Energy readout | 64 | 127 terms | Per-term 30.455 ms | Plan 1.671 ms | 18.22× |
| Full VQE loop | 8 | 6 updates | Shift 33.78 ms | Adjoint 3.16 ms | 10.70× |
| Full VQE loop | 64 | 11 updates | Shift 14.32 s | Adjoint 0.932 s | 15.37× |
| Full VQE loop | 64 | Global MPS required | Standard adjoint 938.86 ms | Factored reverse CZ 520.38 ms | 1.80× |
| Full VQE loop | 64 | Local Ising energy and gradient | Serial windows 5.802 ms | Two-lane windows 3.611 ms | 1.61× |

Matched runs with Stim guide Clifford profiling and check single-wire Z marginals and small state vectors. The native MPS ladder echo uses an explicitly selected bond cap. [Benchmark index](README.md)
