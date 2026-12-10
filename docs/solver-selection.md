# How Quantsim chooses a solver

The planner looks at the gates up to the requested step, which wires interact, and what the caller wants to read. Preparing a state for shots, querying one amplitude and requesting an entire statevector can choose different algorithms for the same circuit.

| Circuit or readout | Representation | What stays small |
| --- | --- | --- |
| Clifford gates and supported preparations | Packed stabilizer tableau | Binary generators describe the state. An index reconstructs the phase and magnitude of a requested basis amplitude. |
| Independent wires or disconnected groups | Product or grouped state | Each group has its own amplitude table. Interactions can join groups. |
| Local interactions along a chain or a few strips | Paired-site matrix product state (MPS) | The bonds store correlations between neighboring sites. The automatic path checks their size and can retry grouped evolution. |
| Basis permutations and phases on an eligible preparation | Phase and permutation readout | Gates determine how to permute a requested address and accumulate its phase. The editor can keep the index for scrolling and plotting. |
| Exchange gates that preserve an excitation count | Fixed-charge amplitude lookup | The solver enumerates the allowed excitations on the participating wires. Fixed requested bits can shrink that sector further. |
| Requested amplitudes on overlapping gate groups | Tensor contraction | Local gate tensors are joined along shared wire indices. The planner prices storage, cuts and shared contractions. Larger batches that vary on a small set of output bits can reuse tensors across pages, even when addresses arrive out of order. |
| General small circuits or full exports | Dense statevector | The complete vector holds one complex amplitude per basis state. An eligible complete forward QFT can use an FFT when snapshots are off. |

**Est. simulation RAM** includes the modeled solver workspaces and the readout the editor will build. A grouped join may temporarily keep the input and output tables together. For MPS the estimate also covers factorization scratch and an admitted grouped retry. The browser, interface and allocator use additional memory. The walkthrough applies its own workspace budget when preparing individual readouts. When a backward cone is too expensive, the editor can split it at an earlier timestep, prepare its independent components, and evolve only the wires that can affect the requested probabilities. Wires that last interacted with each other can share that evolution, even if each has since had local rotations. The planner prices both outputs together and falls back to a single output if needed. It sums every branch and charges the computations to a shared work allowance per step. For harder wire probabilities, the walkthrough can combine each gate with its complex conjugate and sum out the unobserved wires in an order chosen for the circuit. A SWAP moves the requested wire label backward through the circuit. Two requested wires can share intermediate tensors. The planner charges packing and contraction against the remaining work and bounds the live numerical buffers.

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
