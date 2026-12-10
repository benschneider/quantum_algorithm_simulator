# Solver checkpoint · 10 December 2026

Quantsim can answer some questions about a circuit long after storing its entire state would become impractical. A single amplitude asks about one output bit string. A wire probability sums over every output with a given bit value. Drawing independent samples requires a way to choose whole strings with the correct probabilities. Each task can favor a different calculation.

## What carries over to other circuits?

| What helped | What the solver can use | Where it stops helping |
| --- | --- | --- |
| Remove gates that undo one another | For a fixed prefix, check that the two gates are inverses and adjacent on every wire they touch. Operations on disjoint wires can sit between them. | An intervening operation on a shared wire can change the answer. An edited angle can break the cancellation. |
| Track only reachable configurations | If a region preserves the number of occupied wires, evolve its amplitudes within that population sector. The planner can also use exact parity constraints to discard impossible outputs. | An operation that mixes sectors needs a supported change of representation or a fallback. Even a single allowed sector can be large. |
| Reuse the part of a circuit shared by many questions | Batched contractions can share tensors when the requested addresses agree on the bits that affect a region. For repeated edits in a small window, Rust callers can prepare a local amplitude response and apply different gate matrices. | Storing every intermediate can cost more than recomputing it. Reuse depends on the addresses, gate window and available memory. |
| Read entanglement from the state already in memory | The Inspector can compute the Schmidt spectrum for supported cuts of grouped and paired-site MPS states. For a cut that crosses the MPS chain several times, it considers both sweep directions. | If the state readout exceeds its allowance, the Inspector identifies it as unavailable and reports the circuit-derived bound separately. |

## How far did we get on Sycamore?

On the calibrated 53-wire seed-zero circuit, the offline calculation completed the **all-zero output amplitude through editor step 52 of 81**. At step 53, we independently checked **453 of the 32,768 partial contributions** in one saved contraction order. Those complex contributions must all be summed before that order yields an amplitude. Separate calculations reached step 58 for selected single-wire and two-wire probabilities. Stepping through all 81 layers in the editor displays the circuit even where a readout exceeds its budget.

Two findings guide the next experiment. Sharing small intermediate tensors across two workers helped on a checked batch. With one worker a simpler cache took about the same time and used less memory. Also, rearranging 16 contributions into a small matrix gave a poor low-rank approximation in each of the three balanced partitions. This was a test of one batch. Compression could still work inside an individual region.

## What remains open?

- **Choose reuse by cost.** The Rust solver already supports shared caches. The newer rule for picking both the batch and its cache locations is an offline prototype. Before adopting it, compare against the existing cache across edited circuits, scattered addresses and worker counts. Charge planning time, intermediate storage and per-worker scratch space.
- **Test regional approximations where the answer is known.** One candidate is to represent the effect of a region on its neighbors with messages, then add corrections for closed loops. Start on exact patches and the complete step-44 control. Measure complex amplitude error as each correction is added and account for the cost of constructing the messages.
- **Keep sampling as its own milestone.** A full-depth, independently checked sampling run under 4 GiB is still open. Verifying a few amplitudes or wire probabilities alone cannot establish the distribution or independence of a million samples.
