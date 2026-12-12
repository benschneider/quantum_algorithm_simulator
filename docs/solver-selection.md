# How Quantsim chooses a solver

The planner looks at the gates up to the requested step, which wires interact, and what the caller wants to read. Preparing a state for shots, querying one amplitude and requesting an entire statevector can choose different algorithms for the same circuit.

| Circuit or readout | Representation | What stays small |
| --- | --- | --- |
| Clifford gates and supported preparations | Packed stabilizer tableau | Binary generators describe the state. An index reconstructs the phase and magnitude of a requested basis amplitude. |
| Independent wires or disconnected groups | Product or grouped state | Each group has its own amplitude table. Interactions can join groups. |
| Local interactions along a chain or a few strips | Paired-site matrix product state (MPS) | The bonds store correlations between neighboring sites. The automatic path checks their size and can retry grouped evolution. |
| Basis permutations and phases on an eligible preparation | Phase and permutation readout | Gates determine how to permute a requested address and accumulate its phase. The editor can keep the index for scrolling and plotting. |
| Exchange gates that preserve an excitation count | Fixed-charge amplitude lookup | The solver enumerates the allowed excitations on the participating wires. Fixed requested bits can shrink that sector further. |
| Two wire probabilities after a shared exchange or diagonal interaction | Factored Pauli contraction in **Resolve missing wires** | When a folded contraction declines, an eligible pair can share a calculation. The solver tracks which operator terms the gates can connect and reuses intermediate results across slices. |
| Requested amplitudes on overlapping gate groups | Tensor contraction | Local gate tensors are joined along shared wire indices. The planner prices storage, cuts and shared contractions. Larger batches that vary on a small set of output bits can reuse tensors across pages, even when addresses arrive out of order. |
| General small circuits or full exports | Dense statevector | The complete vector holds one complex amplitude per basis state. An eligible complete forward QFT can use an FFT when snapshots are off. |

**Est. simulation RAM** includes the modeled solver workspaces and the readout the editor will build. A grouped join may temporarily keep the input and output tables together. For MPS the estimate also covers factorization scratch and an admitted grouped retry. The browser, interface and allocator use additional memory. The walkthrough applies its own workspace budget when preparing individual readouts. When a backward cone is too expensive, the editor can split it at an earlier timestep, prepare its independent components, and evolve only the wires that can affect the requested probabilities. Wires that last interacted with each other can share that evolution, even if each has since had local rotations. The planner prices both outputs together and falls back to a single output if needed. It sums every branch and charges the computations to a shared work allowance per step. For harder wire probabilities, the walkthrough can combine each gate with its complex conjugate and sum out the unobserved wires in an order chosen for the circuit. A SWAP moves the requested wire label backward through the circuit. Two requested wires can share intermediate tensors. The planner charges packing and contraction against the remaining work and bounds the live numerical buffers.

## Sampling from prefix amplitudes in Rust

When you need joint shots and individual prefix amplitudes are affordable, you can explicitly prepare a gate-by-gate sampler. Shots that agree outside the current gate use the same conditional probabilities and each makes its own random draw. The batch size controls how many trajectories can share a lookup. Large batches can also increase contraction workspace. The prefix amplitude planner chooses a route for each query. [Sampling method](https://doi.org/10.1103/PhysRevLett.128.220503)

```rust
use std::num::NonZeroUsize;
use quantsim_core::circuits::load_template;

let circuit = load_template("bell").unwrap();
let sampler = circuit.prepare_gate_by_gate_sampler(circuit.steps.len()).unwrap();
let shots = sampler.sample(32, 311, NonZeroUsize::new(16).unwrap()).unwrap();
assert_eq!(shots.len(), 32);
assert!(shots.iter().all(|&word| word == 0 || word == 3));
let joint = sampler.sample_joint(32, 311, NonZeroUsize::new(2).unwrap()).unwrap();
assert!(joint.iter().all(|&word| word == 0 || word == 3));
```

For single-gate `sample`, a definite input bit can also rule out rows of a later gate. The sampler carries forward every output bit that agrees across all reachable rows. If only one output remains, it updates the word directly and consumes the usual random draw to preserve the seeded sequence. Hadamards and other mixing gates can make a bit uncertain again. Parameterized gates use their full family support, so even very small rotations retain their possible outcomes.

For a single trajectory, `sample_joint` can combine up to four disjoint gates in one editor column. It computes the probabilities of their allowed **joint** outcomes, including correlations between wires. A gate with only one allowed output updates the sampled bits directly. Larger groups can save contractions and increase peak memory. Group size is explicit and can change the sequence produced by a seed.

For a joint update whose mixing gates each act on a certified product wire, the sampler computes their outcome probabilities directly from the individual wire states. An interaction that can introduce entanglement ends the single-wire shortcut on the affected wires. SWAP moves the wire state and its certificate together, and other disjoint wires can still use local probabilities.

The sampler can also evolve independent groups of entangled wires. It tracks connections in the circuit prefix and uses the Grouped engine for components of up to 12 wires. To draw the bits touched by a gate, it fixes the other bits in those components and normalizes the weights of the candidate outcomes. Disconnected components outside the update contribute a common factor that cancels. When the first join crosses 12 wires, the sampler can retain the incoming complex amplitudes for the rest of that column. For each proposed output, a gate row with two possible inputs adds one binary choice. The sampler sums these choices in an order that keeps intermediate tables small. It returns to ordinary prefix queries for wider gate rows, over-budget contractions, or affected draws in later columns. Saved input factors and weight tables share a 1 MiB payload allowance per sampling call. Other state, inputs and readouts also use memory.

When a joint lookup uses the Blocks tensor contraction solver, the sampler can reuse its network through a run of one-wire gates. Each gate rotates the two output rows on its wire. Only intermediate results that depend on that wire need to be cleared. The tree is built on the next lookup, and both serial and batched trajectories can reuse it. Cached subtree values have a separate 1 MiB estimated storage allowance. A batch whose tree would exceed two million complex multiply-accumulates without cache hits returns to the ordinary prefix planner. The next multiwire operation ends the reuse window.

For independent runs with explicit seeds, `sample_joint_seeds(&seeds, max_gates, batch_size)` returns one word per seed in input order. A batch advances the shots together and the amplitude planner can reuse intermediate tensors across different output strings. Each shot normalizes its own candidate probabilities and makes its own random draw. Repeating a seed replays the same trajectory up to floating-point differences at probability boundaries. A smaller batch can use less memory. With narrow lookups the sampler advances several batches through the same gate before moving on. This lets them reuse a contraction order while each lookup keeps its requested width.

If the block planner declines a batch of output addresses and a grouped factor could exceed the 64 MiB block workspace, the amplitude planner can retry with one varying output bit fixed to 0 and then to 1. Both halves use the same circuit prefix. The sampler collects the amplitudes in their original order before making its draw. The 64 MiB threshold refers to modeled contraction buffers. Peak process memory also includes the rest of the simulator and its libraries.

## Indexed amplitudes after a terminal basis permutation

A final X, SWAP or CX can be accounted for by working backward from a requested bit string. Repeating a basis address in a batch preserves its value and position. Use the authored circuit for seeded shots because a different sampling procedure can change the order of outcomes.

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

## Check a planned route against the returned state

This example prepares the same 24-wire GHZ state with a chain or a fanout. A phase and a final basis change show how the answer depends on both topology and readout. Checking the returned state also exercises the solver's ability to execute its plan within the given budget.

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

The native amplitude planner can also detect symmetry-forbidden outputs, cancel inverse gate pairs on unaffected wires, and cache a contraction order across compatible angle edits. A two-wire gate can also simplify to a one-wire operation when one input is an independent X or Y eigenstate and the gate preserves that axis. The other wire can already be entangled. Each evaluation reads the current gate values. A bounded search can decline a contraction when its estimated work or memory is too large.

[Compact planning and execution](../crates/quantsim_core/src/core/compact.rs) · [Amplitude readout](../crates/quantsim_core/src/core/compact/amplitude.rs) · [Tensor contraction](../crates/quantsim_core/src/core/compact/blocks.rs) · [Editor dispatch](../crates/quantsim_ui/src/handlers/simulation_handler.rs)
