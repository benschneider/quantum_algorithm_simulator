# Contracting the depth-three MaxCut objective and gradient

December 5, 2026. The previous [spatial sweep](README.md) stopped after planning 30-wire neighborhoods because its dense verification cap was 14 wires. We lifted the spatial MPS worker's cap to 30, ran it as a reference, and added a reusable [parity circuit plan](../../../crates/quantsim_core/src/core/parity_network.rs) to Quantsim. The new core API accepts a uniform product input, weighted phases on odd parity over arbitrary wire sets, X rotations, and a product of Z observables. It computes the expectation and all derivatives, including shared parameters. It is opt-in. The graph extractor and relabeling experiment live in this benchmark. The editor, sampler and automatic solver retain their previous behavior.

## From circuit to contraction

1. Extract the local circuit for each edge as in the previous experiment. Compare complete gate lists to share repeated calculations. The native extractor reuses its adjacency lists and working arrays.
2. For each distinct list, iteratively label vertices by their previous label and sorted neighbor labels, starting with a separate label for the measured endpoints. Try breadth-first numbering from both orientations of the edge. Compare complete relabeled gate lists including the mixers in each layer. Only an equal list allows sharing. This is sufficient for the homogeneous layers in this benchmark. Refinement can miss equivalences. Weighted circuits would need weights and parameter identities in the key as well.
3. Form the product of the circuit with its conjugate, sharing the final bit on each wire. Diagonal gates leave the bit in place. Each X mixer adds one binary variable on each branch. Its matrix entry is cos(θ) for unchanged bits and −i sin(θ) for a flip on the forward branch. Input normalization and the sign of the Z product are attached to the shared final bits.
4. Eliminate a variable with the fewest remaining neighbors. Multiply its incident tables and sum over its two values. Record the input mappings and result offsets. Repeat to a scalar. Differentiating the same products in reverse gives the full gradient. Prefix and suffix products avoid division at vanishing entries. Each new binding reuses the order and mappings, allocating fresh numerical buffers.

This computes the entire sum in binary64 without a rank cutoff or sampling. Cancellation and rounding can affect the result. The plan is bounded at 512 binary variables per local circuit, 2,048 gates or parameters, 2²⁰ stored complex entries per traversal and 2²⁴ factor visits. The two value and derivative arenas together occupy at most 32 MiB per evaluation, excluding plan metadata and scratch space. The limits are checked before arena allocation. Exceeding a limit returns an error. The estimates reflect one greedy order and do not establish the optimal width.

## Measured performance

Apple M1 Max, local 0.4.5 development tree, one worker. Medians from three fresh processes. First wall time starts with the edge list in Python and includes writing the inputs, starting the process, extraction, plan compilation, evaluation and reading results. Graph generation and verification are excluded. Reused time is the median of per-process means over eight changing bindings after the first, measured inside Rust, including aggregation. RSS is the first-binding native worker high water, excluding Python. Each timing covers the cut and every derivative. The graph seed is 311. The irregular sample deletes edges using seed 701.

| Graph | Wires | Depth | Planner | Evaluations | First wall ms | Reused ms | Peak worker MiB |
|---|---:|---:|---|---:|---:|---:|---:|
| Cubic | 4,096 | 3 | Python | 83 | 161.39 | 11.202 | 6.14 |
| Cubic | 4,096 | 3 | Native | 83 | 32.48 | 11.161 | 6.47 |
| Cubic | 4,096 | 3 | Native, relabeled | 12 | 16.70 | 1.531 | 3.80 |
| Cubic | 128 | 3 | Native | 99 | 44.45 | 27.122 | 8.17 |
| Cubic | 128 | 3 | Native, relabeled | 33 | 22.15 | 10.149 | 5.92 |
| Irregular | 128 | 3 | Native | 119 | 19.13 | 5.949 | 5.83 |
| Irregular | 128 | 3 | Native, relabeled | 104 | 18.49 | 5.219 | 6.11 |
| Cycle | 4,096 | 4 | Native | 1 | 8.76 | 0.084 | 2.66 |
| Cycle | 4,096 | 4 | Native, relabeled | 1 | 8.75 | 0.082 | 2.61 |
| Cubic | 4,096 | 2 | Native | 16 | 9.56 | 0.293 | 3.12 |
| Cubic | 4,096 | 2 | Native, relabeled | 6 | 9.63 | 0.099 | 3.16 |

The 4,096-wire cubic graph has 6,144 edges. At depth three, the first grouping finds 83 different gate lists. Relabeling reduces this to 12. The largest local circuit contains 30 wires, while the largest elimination step visits 2¹¹ assignments. On the 128-wire graph the same maximum local wire count needs a step with 2¹⁴ assignments. The graph has more short cycles and fewer equivalent neighborhoods. The number of distinct circuits and the size of their intermediate tables are separate costs. The cycle provides a control where relabeling brings no additional sharing. [Paired trials](network-planner.csv) include the original Python extraction, native extraction and native extraction with relabeling.

## Independent checks and limitations

At the first binding the 4,096-wire depth-three expected cut was 2,721.355943541833. The spatial reference ran all 83 original neighborhoods through the paired-site MPS with swap routing, gate decomposition and reverse gradients. The refined contraction agreed within 1.90e-14 per local cut or derivative. Absolute difference after summing all edges was 1.23e-11 for the cut and at most 6.37e-11 for any of the six derivatives. [Per-neighborhood reference and totals](network-wide.csv). The MPS calculation uses the same neighborhood derivation. Independent full-register dense checks at ten wires cover all nine bindings and the neighborhood derivation, with maximum absolute error below 1.43e-14 on the unrefined plan. For wide circuits the spatial comparison covers the first binding. Subsequent bindings compare extraction and sharing strategies within the new solver. [Reference checks](network-checks.csv) include an irregular graph. Reference timings are single diagnostic runs using the original number of templates, with no peer simulator ranking implied.

The native and Python extractors give identical ordered keys and multiplicities. Without relabeling all output bits agree. With relabeling the representative and summation order can change, so the trials compare numerical differences across bindings. Core integration tests compare independent full states and forward derivatives for 50 weighted random circuits on 3–7 wires with up to four-wire phases, reused and unused slots, zero and tiny angles, and arbitrary measured Z products. They also test invalid inputs, disconnected components and resource rejection. All 467 core tests with all features passed. The three new integration tests ran in WebAssembly under Node. Browser deployment and full-register sampling are outside this experiment.

## Next boundary

The [planning survey](network-survey.csv) uses the same budget for every case. At 4,096 wires and depth four all 54 refined templates fit, with a maximum of 62 wires and an estimated 12,118,912 bytes for the largest pair of arenas. At 128 wires and depth four the plan declines 91 of 192 edges. At depth five, 1,603 of 6,144 edges on the larger graph are declined and all 192 on the smaller graph are declined. These are planning results without evaluations. A different elimination order or summing separate assignments to a small number of variables could reduce storage. Check the full objective with independent references before treating admission as a successful computation.

## Replay

Use Python with NumPy, Rust and the cached project dependencies. From this directory run `python network_sweep.py` for the reference checks, `python planner_sweep.py` for the paired timings, `python verify_wide.py` for per-template MPS comparisons and `python survey.py` for the budget survey. The spatial reference takes several minutes. `python check_wasm.py` requires the wasm32-unknown-unknown target and Node. The core module contains a runnable two-wire example.

[Completed depth-four evaluations and remaining admission boundary](depth-four/README.md)
