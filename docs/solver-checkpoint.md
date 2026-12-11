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

### How many individual wires could the editor read at 1 MiB?

On 10 December 2026 we ran **Resolve missing wires** at each of the 82 prefixes of the 53-wire circuit at `46a7e4d`. We repeated the sweep after reversing the wire labels and adding 0.31 radians to every fSim exchange angle. Both circuits returned all 53 probabilities through step 34. Step 35 applies 24 fSim gates. The quick read returned eight wires on each circuit.

| Editor readout at 1 MiB | Original | Edited |
| --- | ---: | ---: |
| Wires after Resolve at step 35 | 23 of 53 | 22 of 53 |
| Last step with any wire probability | 62 | 58 |
| Wire probabilities checked across the sweep | 2,047 | 2,031 |
| Largest absolute difference from the Cirq reference | 2.06 × 10⁻⁷ | 2.80 × 10⁻⁷ |

At step 35 the resolver spent its remaining work allowance trying one pair and then its two endpoints. Fourteen original groups and fifteen edited groups never got a turn. Given a fresh allowance individually, 16 of the missing original wires and 19 of the missing edited wires fit the same memory budget. Reversing just the labels also changed which wires the queue reached. This points to ordering the requests by the interactions they depend on. The 1 MiB limit covers modeled contraction workspace. Peak process memory in these native runs was 16.13 MiB and 16.97 MiB respectively.

The independent check contracted each wire’s backward cone with Cirq gate matrices in double precision. For the original it used the published angles, and for the edit it used the parameters after the editor’s float32 import. These are individual probabilities of measuring 1. Joint sampling has its own verification below.

We then ranked missing wires by the number of paths feeding them through earlier two-wire interactions. Wires that share their last interaction can share a contraction. If that pair declines, other groups get a turn before its endpoints are tried separately. At the same limits this returned **41 of 53 wires at step 35** and **29 at step 39** on both circuits. They now expose the same physical wires through step 62. Cirq checked all 4,494 displayed values, including 416 additional ones. Every previously displayed probability kept its exact floating-point value.

At step 35, median Resolve time across three fresh native runs rose from 1.10 s to 1.95 s on the original and from 0.85 s to 1.95 s on the edit. The ranked requests used 1,024,368 bytes of peak sliced workspace in both cases.

All twelve missing wires at step 35 still declined when given fresh requests, even with twice the workspace. With 1 MiB and twice the per-request work allowance, two more single-wire contractions succeeded in each circuit. Each used 860,200 bytes of estimated tensor workspace and about 1.05 billion work units. Those two contractions give a concrete target for improving the contraction order under the editor’s one-billion-unit limit.

The sliced solver now tries a different way to group the tensors when its first contraction trees exceed the budget. It takes one traversal of the network, finds the cheapest grouping of consecutive tensors along it, then prices the slices and the search. At step 35 this returns q16 and q25 together in **973,648 bytes and 998,735,462 modeled work units**. Separate calls for those wires still decline. The same rule also recovered q1 alongside q0 on a 20-wire grid with mixed gates at 11 and 12 rounds.

On both Sycamore circuits **Resolve missing wires** went from **41 to 43 of 53** at each of steps 35–38. The other 78 prefixes retained their coverage. Median step-35 Resolve time across three matched native runs rose from 1.96 to 2.68 seconds on the original and from 1.97 to 2.71 seconds on the edit. All 4,494 previously displayed values were bit-for-bit identical. The 16 newly displayed values agreed with the independent Cirq contractions within 6.81 × 10⁻¹⁰ on the original and 1.73 × 10⁻¹⁵ on the edit. The WebAssembly editor also returned 43 wires at step 35 on both circuits, with 967,032 bytes of modeled workspace for the pair.

## What remains open?

- **Choose reuse by cost.** For a large batch of nearby addresses, the Rust solver can group them into pages and retain contractions that depend only on unchanged bits. If that plan declines, it can price a single contraction with the varying output bits left open. Selecting cache locations jointly with a general batch partition remains an offline prototype. Before adopting it, compare against the existing cache across edited circuits, scattered addresses and worker counts. Charge planning time, intermediate storage and per-worker scratch space.
- **Check whether loop corrections converge.** On a 16-wire Sycamore patch at step 24, adding simple cycles through length six reduced relative amplitude error from 2.16% to 0.095% when the gates between columns were weakened. With the original gates, the same four-bit regions gave 42–107% error across two initializations. A small message residual alone cannot certify an amplitude. [Loop series expansions for tensor networks](https://arxiv.org/abs/2409.03108)
- **Compare exact sampling from prefix amplitudes.** Bravyi, Gosset and Liu update a sampled bit string after each gate. For a two-wire gate, fix the other bits and calculate up to four amplitudes of the new circuit prefix. Resample the two bits in proportion to those squared magnitudes. This is a candidate when Quantsim can afford those prefix amplitudes. The cost of a complete independent shot is the relevant comparison. [How to simulate quantum measurement without computing marginals](https://doi.org/10.1103/PhysRevLett.128.220503)
- **Try local spin observables on a lattice.** Tindall and Fishman use messages between neighboring tensors to choose convenient coordinates for their shared indices. The resulting approximation to the surrounding network helped Tindall and colleagues estimate observables on IBM’s 127-qubit kicked Ising circuit. A comparable Quantsim test would vary the interaction strength and check a local magnetization against exact contractions at small widths. [Gauging tensor networks with belief propagation](https://arxiv.org/abs/2306.17837) · [Eagle kicked Ising experiment](https://doi.org/10.1103/PRXQuantum.5.010308)
- **Keep sampling as its own milestone.** A full-depth, independently checked sampling run under 4 GiB is still open. Verifying a few amplitudes or wire probabilities alone cannot establish the distribution or independence of a million samples.
