# Solver checkpoint · 11 December 2026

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

At step 35 the remaining ten wires form five pairs. Each pair depends on 43–50 earlier wires. At 1 MiB and one billion work units per group, all five pairs and all ten individual requests still declined on both circuits, even with a fresh allowance for every request. An offline calculation recovered all twenty individual probabilities with larger allowances and matched an independent Cirq contraction within 5.81 × 10⁻¹⁰.

For the closest pair, q31/q39 (q21/q13 on the edit), a general unitary identity helped. An identity operator stays identity through a unitary gate, so some products in the Pauli basis are exactly zero. Skipping those products reduced the measured complex multiply-add count from 1.314 billion to 785.3 million on the same contraction tree. The prototype still materialized a 64 MiB intermediate.

On 11 December we tested retaining intermediate blocks across slices. On a real-valued Pauli contraction, eight cached blocks served 1,630 repeat requests over 256 slices. Native evaluation took 0.92 s on both circuits, down from 1.17 s with the cache off. The cached run used 999,504 bytes for its native buffers and stack. Even with a supplied contraction order, preparation, cache planning and execution cost 2.544 billion modeled units. Discovering the order from scratch also exceeded 1 MiB. At the editor's one-billion-unit limit both pairs stay unknown. In a separate run with a higher work allowance, all four probabilities agreed with Cirq within 2.49 × 10⁻¹⁴.

### What fits under 2 MiB per group?

With 2 MiB per group, a research prototype recovered both probabilities for q31/q39 and the edited q21/q13 at step 35. It found the contraction order and cuts from the gates, evaluated conjugate Pauli contributions once, and retained blocks whose inputs stayed the same between slices. On the same factored tree, reuse reduced complex multiply-adds from 1.084 billion to 570.1 million. Each cold query used 2,069,424 bytes of additional group workspace and 964,830,223 modeled work units, including a 90-million-unit allowance for finding the tree and cuts. All four probabilities agreed with Cirq within 4.56 × 10⁻¹⁵. Before this method entered the Rust planner, the editor returned 43 of 53 wires on each circuit at this budget.

On 11 December the Rust **Resolve missing wires** action recovered **45 of 53** on both circuits at step 35. The quick pass supplied eight wire probabilities. When the folded contraction declined the shared pair, the planner used the remaining group work to find a tree and eight binary cuts from the gates. It summed all 256 slices before displaying either result. The other eight wires remained unknown. At 1 MiB, Resolve retained the earlier 43-wire coverage. If a folded tree's packed operands exceed the first estimate and push it over budget, the planner uses that overrun to search once for a smaller tree. Both searches draw from the same group allowance.

| Circuit | Newly recovered P(1) | Largest difference from Cirq, new wires | Largest difference from Cirq, all 45 |
| --- | --- | ---: | ---: |
| Original | q31 0.498938572506, q39 0.500558556976 | 4.6e-15 | 1.32e-10 |
| Reversed wires, fSim exchange angle +0.31 rad | q21 0.497292102737, q13 0.492566525799 | 4.3e-15 | 1.89e-10 |

On native ARM64 the new pair used 951.3 million modeled work units on each circuit. That includes the first folded attempt, finding the cuts, choosing the cache and evaluating it. The planner reserved 2,096,928 bytes. A separate allocation audit measured at most 2,032,832 bytes for the pair, adding the allocator-rounded heap peak to the full worker-stack high-water mark. The 2 MiB limit applies to the additional workspace for one group. With two more probabilities, median Resolve time on one worker rose from 2.55 to 3.57 seconds on the original and from 2.56 to 3.57 seconds on the edit over three runs. Median whole-process peak RSS was 19.1 and 19.4 MiB respectively. On WebAssembly the pair used 949.4 million units and 2,096,864 bytes of modeled workspace. Both editors kept their four-billion-unit allowance for the whole step.

Cirq used complex128 gate matrices at the same imported angles. In matched native runs each of the previous 43 probabilities retained its exact floating-point value. Repeat the check on both circuits with `cargo test --release -p quantsim_ui --lib step35_resolve_recovers_shared_fsim_pairs_at_two_mib`. [Editor regression](../crates/quantsim_ui/src/handlers/menu_bar_handler/sycamore_sampling_tests.rs) · [Wire-by-wire Cirq values](../crates/quantsim_ui/tests/data/sycamore-53-step35-cirq.json)

### Can we read all 53 wires at steps 53 and 54?

The editor returned three probabilities at both steps on both circuits at 8 and 256 MiB per group. Resolve consumed its four-billion-unit allowance each time. Independent Cirq contractions checked q0, q1 and q52 on the original and q52, q51 and q0 on the reversed-wire angle edit. Run `cargo test --release -p quantsim_ui --lib sycamore_deep_wire_coverage -- --ignored --nocapture` to repeat the editor check.

On the original, giving each wire a fresh four billion units and 256 MiB in the Rust sliced solver also returned just those three at both steps. Retrying all 50 outstanding wires individually at step 53 with 100 billion units and 2 GiB of modeled workspace per request took 189 s summed across requests. Four more succeeded. The 40 Rz gates at step 54 preserve every computational-basis probability. The table compares the Rust step-53 results with independent complex128 Cirq gate contractions at step 54, using the editor's imported angles.

| Wire | P(1) | Modeled work (billions) | Modeled workspace MiB |
|---|---:|---:|---:|
| q27 | 0.500054822503 | 8.66 | 41.2 |
| q49 | 0.499842488526 | 66.85 | 50.1 |
| q50 | 0.500020118908 | 66.85 | 50.1 |
| q51 | 0.500220065032 | 51.87 | 40.2 |

All seven agreed within 4 × 10⁻¹⁵ absolute error. Retrying the 21 remaining mutual last-interaction pairs at the larger allowance recovered no further wires. The q28/q29 request alone took 124 of 136 seconds before declining. Its process reached about 2.58 GiB RSS in a spot check, so the modeled workspace is unsuitable as a hard process limit. Timings include contention with other checks. These runs leave 46 probabilities unknown on the original. The larger retry was not run on the edit. The separate Cirq/cotengra search also found a step-54 contraction for q29 with P(1) = 0.500428466732, about 223 billion modeled multiplications and 544 MiB of estimated tensor storage. This was a reference-only result in the initial sweep. None of these marginals provides the complete output amplitude.

### Why did a different partition recover q28 and q29?

The earlier cotengra run varied partition balance using KaHyPar, refined subtrees and sliced for memory. It allowed up to 300 billion estimated multiplications. Quantsim had 100 billion work units including planning and data movement. These counters differ. The saved q29 reference contains the result and cost, not the winning sequence of splits.

On the 163 folded tensors for q29, all 48 initial Rust orders required over 136 billion modeled units before slicing. Each recursive split required at least 25% of the vertices on each side. Tightening the tensor footprint with more slices could not recover that cost. A separate search allowing a 10% minority found an order within the same 20-index and eight-cut limits. It can separate a small cluster without also moving part of its larger neighbor. A triangle linked to a clique by a single edge exercises this behavior independently of Sycamore.

The shared Rust planner retries only after the ordinary searches decline and a full 48-trial retry fits 4% of the remaining work. It debits three times the usual trial price for deeper recursion, even on failure. The original cost and workspace checks still apply. The retry does not depend on the circuit name, wire numbers or gate family.

| Original circuit | Earlier native coverage | With retry | Editor at 8 or 256 MiB |
|---|---:|---:|---:|
| Step 53 | 7/53 | 9/53 | 3/53 |
| Step 54 | 7/53 inferred from diagonal layer | 9/53 | 3/53 |

The new native sweep requested each wire separately at both depths with 2 GiB and 100 billion work units per request. Both new readouts used 256 slice assignments, 62.74 billion modeled units and 48.2 MiB of estimated workspace each. They took 89–90 seconds each during concurrent work on ARM64 macOS, with up to five single-worker requests in flight. This timing includes planning and contention. Workspace excludes process overhead. The editor keeps its one-billion allowance per group and four billion per step. The angle-edited editor control also stayed at three wires.

| Wire | Rust P(1), both steps | Cirq complex128 at step 54 |
|---|---:|---:|
| q28 | 0.4998389034732843 | 0.4998389034732808 |
| q29 | 0.5004284667321344 | 0.5004284667321306 |

The q28 reference came from a fresh independent contraction and q29 from the earlier recorded contraction. The other 44 marginals remain unknown. Reproduce the two large reference checks with `cargo test --release --manifest-path crates/quantsim_core/Cargo.toml --test temporal_marginal_edits asymmetric_partitions -- --ignored`.

### Does local connectivity improve partition balance?

The shared planner keeps the fixed 25% search and its 10% retry. For each region of an adaptive trial it counts the incident edge ends, including parallel edges. If at least one in eight leads outside the region, each child must receive at least a quarter of the vertices. Otherwise a child can take as few as one in twelve. This heuristic lets a loosely connected cluster split away while discouraging cuts that leave most of an already large boundary on one side.

An adaptive-only retry kept the same nine probabilities at both depths. Combining the fixed search with 12 adaptive trials lowered the q28 and q29 price only from 62.74 to 62.36 billion units per wire. A cheaper order appeared on adaptive trial 18. The planner now allows up to 24 adaptive trials after the fixed retry, sharing its 4% planning allowance. If a fixed plan fits, adaptive planning may spend at most 1% of that plan's price and must leave enough work to execute it. Both thresholds were explored on the same circuit and may change with other workloads.

The final combined search returned q0, q1, q27–29 and q49–52 at each step. We called `TemporalMarginalSearch::sliced_readout` separately for every wire at depths 53 and 54 of `sycamore_sampling_53`, with 2 GiB and 100 billion work units per request. All 18 probabilities matched the saved Cirq references within 3.89 × 10⁻¹⁵ and the previous Rust values within 1.12 × 10⁻¹⁶. The smaller editor budgets still returned three wires on both circuits.

| Per depth | Fixed retries | Fixed plus adaptive |
|---|---:|---:|
| Wires resolved | 9/53 | 9/53 |
| Modeled work per q28 or q29, including planning | 62.74 billion | 54.16 billion |
| Modeled workspace per q28 or q29 | 48.2 MiB | 48.4 MiB |
| Modeled work for all nine successful requests | 320.31 billion | 303.15 billion |

The work totals exclude the 44 declined queries per depth, which can now spend more time searching. The final 106-request sweep including declines took 157.4 s on ARM64 macOS with up to five concurrent single-worker release processes. Maximum individual process RSS was 105.5 MiB. Compilations and tests overlapped the sweep, so the work reduction does not establish a wall-clock speedup. For q48 even the best of the 12 extra orders in a separate diagnostic cost about 540 billion units before slicing. That is a cost for the sampled orders, not a lower bound for every possible tree.

### When does more workspace reduce the work?

We kept the work allowance at one billion units per group and four billion per editor step. The original and edited 53-wire circuits gave the same counts in every row. The last two columns follow the same newly recovered pair at step 35, q31/q39 on the original and q21/q13 on the edit.

| Workspace per group | Wires resolved at step 35 | Wires resolved at step 39 | Slices for the pair | Modeled work for the pair, including planning |
| ---: | ---: | ---: | ---: | ---: |
| 2 MiB | 45/53 | 31/53 | 256 | 951 million |
| 8 MiB | 45/53 | 35/53 | 16 | 586 million |
| 32 MiB | 45/53 | 35/53 | 4 | 562 million |

Going from 2 to 8 MiB let the solver sum more terms together. All displayed probabilities at step 39 agreed with independent Cirq contractions within 5.15 × 10⁻⁹. The six wires per circuit newly checked for this sweep agreed within 4.67 × 10⁻¹⁵. At step 35 a fresh, separate request at 32 MiB also resolved q24/q34 (q28/q18 on the edit) in 811 million units. A single editor Resolve at the same memory allowance still returned 45 wires. With four billion units per individual request, three of the four outstanding pairs could be read on each circuit. The remaining pair was q22/q32, or q30/q20 on the edit.

The planner can also spend more when given more work. At 32 MiB the original q31/q39 request took 0.56 seconds with a one-billion-unit allowance and 1.58 seconds with four billion units. The chosen plans cost 562 million and 1.70 billion modeled units respectively. Keeping the cheaper candidate available as the search expands would make this trade-off explicit.

With 8 MiB per group, the release WebAssembly editor running under Node also displayed the same 35 wires at step 39 on both circuits. Resolve took 4.85 and 4.86 seconds. The module's linear memory grew to 14.56 and 14.81 MiB respectively, including the loaded editor state. Browser tab memory also includes the UI and browser runtime.

### Does changing the order help the dense amplitude?

We fixed the same internal binary indices in two contributions to the all-zero amplitude at each depth. An offline planner then searched the remaining tensor shapes for a cheaper order under a 256 MiB live-tensor allowance. The order depends only on the connections and dimensions, so it can be reused across assignments. The runs used complex128 and one numerical worker. Peak process RSS includes tensor packing and the numerical runtime.

| Prefix of the original circuit | Contributions checked | Existing order, seconds each | New order, seconds each | Peak process RSS, existing / new |
| --- | ---: | ---: | ---: | ---: |
| Step 53 | 2 | 7.03–7.06 | 3.75–3.78 | 418 / 410 MiB |
| Step 81, full depth | 2 | 27.05–27.08 | 25.94–26.03 | 667 / 670 MiB |

At step 53 the new order needed 16 internal slices for each contribution, down from 32. At step 81 both orders needed 32. All four contributions agreed with independently constructed Cirq gate tensors to within 7.74 × 10⁻¹⁴ relative error. Planning once took about 6 seconds at step 53 and 19 seconds at step 81. The table measures numerical evaluation after planning.

For the **complete** sum we separately repriced the saved contraction orders while allowing up to 4 GiB of live tensors. At step 53 restoring one cut reduced the number of outer contributions from 32,768 to 16,384. At step 81 restoring three cuts reduced it from 2⁴⁸ to 2⁴⁵, about 35 trillion. These counts describe specific orders. The verified frontier for a complete all-zero amplitude is still step 52. A complete step-53 amplitude is the next check of whether an improvement cuts enough work across the whole sum. Full-depth sampling also requires joint output probabilities.

### Can a phase check skip work before contracting step 53?

The offline planner found two exact cancellations in the original 53-wire circuit. Between steps 19 and 31 on q19, and between steps 35 and 47 on q36, three 90° rotations carry the Z observable through X and back to −Z. The Z rotations at the ends preserve this relation. If the two outputs of the following fSim agree, it preserves that basis pair. This rules out two of the eight assignments to the incoming wire and the two outputs. The same four-term Walsh filter represents both sets of allowed assignments. Cirq returned zero for every forbidden local transition. Changing the first Y exponent on q19 from 0.5 to 0.501 opened that transition while preserving the q36 cancellation.

For one fixed outer contribution to the step-53 all-zero amplitude, the existing order took 3.74 s on one worker. Exposing the q19 cancellation through extra cuts took 31.12 s for all 128 inner assignments, or 22.15 s for the 96 that could contribute. Detecting both cancellations took 32 ms, included in 65 ms to detect and price the alternatives. Applying their shared filter directly to the two existing gate tensors took 3.74 s to contract the same contribution. On that tree the filter could eliminate 5,120 of 50.13 billion complex multiply-adds before its wire indices were summed out. The masked contributions tested on the original and on a final q43 rotation edit agreed with independent Cirq tensors within 1.27 × 10⁻¹³ relative error.

A separate interval bound used the complex phases inside small groups of gates. Across three saved cut sets and 113 nearby placements per circuit, it certified zero omissions at a total absolute amplitude tolerance of 10⁻¹⁰, including pairs of assignments summed together. An interference control produced an exact zero, and a small rotation turned it into a positive bounded contribution. The production planner keeps its existing order. The complete all-zero amplitude remains verified through step 52.

We also checked whether the already computed 32 × 32 cut matrices could reuse one Walsh-domain filter, as RIFFT reuses a transformed filter. This works when a matrix entry depends only on which bits differ between its row and column. Five independent Rx rotations passed the control with a relative matrix-vector error of 2.22 × 10⁻¹⁶ or less. On two step-53 contributions from each circuit, we tried all 120 relative wire permutations. The best such filter still left 97.2–97.8% relative Frobenius error on the tested matrices. The two local cancellation proofs use only the authored gates. [RIFFT](https://github.com/benschneider/rifft)

### Can a few correlations tell us when to switch?

For a normalized pure state, one Pauli expectation gives the fraction of squared Pauli weight in **all** strings that anticommute with that check, `(1 − |⟨P⟩|²) / 2`. With four independent commuting checks, a 16-point Walsh–Hadamard transform of the squared expectations of their products gives all 16 fractions. The identity is known, leaving 15 expectations to evaluate. This follows from [Gross, Nezami and Walter, Eq. 3.5](https://arxiv.org/pdf/1712.08628#page=20). A reduced state can be mixed even when the full circuit is pure.

The choice of checks mattered. On an eight-wire cluster state, X pairs and Z pairs each spread the weight evenly over the 16 groups. Checking X on a wire together with Z on its CZ neighbors put 100% in one group. Across 11 eight-wire circuits, all 368 fractions agreed with exhaustive Pauli enumeration within 3.22 × 10⁻¹⁵ and with the same calculation from Cirq states within 2.17 × 10⁻⁸.

We also tested a change of basis at the most expensive multiplication in one step-53 contraction order. On a synthetic matrix with 16 hidden blocks, discovering and using the split took 101 ms versus 247 ms directly for 32,768 rows. At 512 rows the first call took 4.97 ms versus 4.86 ms directly. Reusing the prepared split took 1.52 ms. A tiny rotation left a score that rounded to 100% while opening previously zero entries. The exact check kept the direct calculation.

On the original Sycamore circuit and a final q43 rotation edit, a test costing about 0.65 ms ruled out any exact nonidentity Pauli symmetry of the smaller stored operand. Its largest absolute real or imaginary component occurred at a unique address, and every one-bit neighbor was occupied. A Pauli that flips a bit would move that peak. A nontrivial Z product would change the relative sign of at least one neighbor. This test can decline a proposed shortcut. It never authorizes dropping terms.

A separate calculation treated that 512 × 512 operand as a normalized vector on 18 binary indices. Comparing its magnitudes and doubled phases at every XOR shift gave numerical upper bounds of 69.21% and 71.90% on the weight any four independent Pauli checks could put in one group. This took about 42 ms. The two specific splits tested directly could be rejected in 0.02 ms.

Both circuits kept the direct multiplication. Contributions 0 and 1 of 32,768 agreed with independent Cirq tensors within 7.93 × 10⁻¹⁴ relative error. These measurements concern a local tensor in a saved order. The offline experiment left the production selector and complete-amplitude frontier unchanged.

### Does selecting separately at each multiplication help?

An offline experiment replayed each contraction tree with the same order and allowed each merge to choose direct multiplication or verified blocks in the Z or X basis. The selector checked the smaller operand first, tried 2 to 16 blocks and priced the switch on up to 128 rows. The times include rejected attempts and conversion. Both routes started from prepared inputs.

| Workload | Switched merges | Direct | With selection |
| --- | ---: | ---: | ---: |
| 20 wires, structured gates | 4 of 4 | 72.08 ms | 39.70 ms |
| 20 wires, mixed gates | 2 of 4 | 71.62 ms | 58.77 ms |
| 20 wires, random gates | 0 of 4 | 72.03 ms | 72.15 ms |
| Sycamore step 53, one contribution | 0 of 320 | 1,452 ms | 1,452 ms |
| Same prefix with q43 edited | 0 of 320 | 1,435 ms | 1,440 ms |

The 20-wire controls applied four synthetic nine-wire gates on overlapping registers. A second seed gave the same decisions. All 1,048,576 output amplitudes per case matched Cirq within 6.49 × 10⁻¹⁷ absolute error. On Sycamore, six merges accounted for 70% of the modeled arithmetic. Rejecting both kinds of split at those six took under 0.1 ms in the median. Both contributions per circuit retained the earlier agreement with Cirq. The selector checks corresponding leading bits. Reordering just the output bits can hide a useful split, in which case the ordinary contraction still works.

### Can the solver recover blocks after a wire shuffle?

Yes. A local experiment used binary elimination to find parities shared by row and column addresses of nonzero entries. For blocks hidden in the X basis it looked for pairs of bit flips that preserve every entry. It verified the inferred blocks against the entire operand and restored the output order after multiplication.

On the same 20-wire controls it recovered all four sets of 16 blocks under independent input and output wire shuffles and under invertible XOR combinations, on both seeds. For seed 311 the shuffled circuit took 73.02 ms with the earlier selector, 74.05 ms with discovery and 53.53 ms reusing verified coordinates. Building the reusable plan during the first evaluation took 80.17 ms including that evaluation. The first two evaluations together saved about 12 ms. The largest absolute difference from Cirq across the controls was below 4.69 × 10⁻¹⁷.

At Sycamore step 53 we found no such exact split in 558 eligible operand positions per contribution, on IDs 0 and 1 of both circuits. The unique-peak check ruled out 556. The remaining 2 × 8 and 4 × 16 matrices had full affine support rank and no nonzero XOR period. This covers the stored tensors up to 16 MiB with both dimensions at least two, in one contraction order. Other orders and approximate representations remain open.

### Does the step-53 tree contain approximate Pauli structure?

Yes. We normalized each eligible operand as a vector and measured stabilizer purity, the eighth power of its normalized Gowers U³ norm. This is a local test. It does not measure the purity of the 53-wire state. For each of the four contributions above, 220 of 558 operand positions had stabilizer purity of at least 0.5. All 220 belonged to products costing at most 16,384 multiply-adds. The expensive products sometimes contained strong individual correlations even with low overall purity.

At merge 458 the 64 × 64 operand had purity 0.11219 and U³ of 0.76075. Exhaustive enumeration found a Y–Z correlation of magnitude 0.97227 between its row and column bits. Discarding the smaller eigenspace removed only 1.39% of the squared norm, yet changed the final complex contribution by 2.94–18.10% on the original and 2.53–16.41% on the edit. This rules out using that correlation alone to skip the smaller sector at high accuracy.

The broad scan cost 770–779 ms per contribution on one worker. Screening only the 19 right operands with at most 8,192 entries in products costing at least 2²⁶ multiply-adds took 13.5–14.5 ms. The screening estimates guide further tests. No approximation entered the production solver.

### What happens if we keep both Pauli sectors and split again?

The step-53 experiment chose a new basis independently inside each child. On 22 expensive products per contribution, three levels of splitting yielded no reduction in dense or factored work at a relative child tolerance of 10⁻¹². The actual recursive multiplication kept both sectors without truncation. At merge 458 its median time rose from 46 ms directly to 202, 429 and 895 ms at depths one, two and three. Splitting its 64 × 64 operand all the way to individual entries still left 4,096 nonzero values.

One unsplit 128 × 64 operand at merge 541 had numerical rank 32. Using that factorization saved a quarter of the multiply-adds. In a matched timing with 4,096-row tiles, direct multiplication took 37.8 ms versus 39.6 ms factored and 43.9 ms for the original direct operation. Tiling alone gave the best local result. The four checked contributions agreed with Cirq within 8.55 × 10⁻¹⁴ relative error. The complete all-zero amplitude remains verified through step 52.

### Can we share work across edits at step 53?

In an offline test we changed the final q43 XPow exponent from 0.5 to 0.637. For each of two slices we contracted everything except the edited input. The remaining two complex coefficients took 32 bytes and could be summed across slices before applying either input. The original and edit together took 1.435 s per slice versus 2.675 s separately, with 74 ms of additional one-time planning. The first result alone took 1.435 s versus 1.343 s directly. This helps repeated edits when the rest of the network stays fixed. Every slice still needs its own calculation.

Packing one panel at a time lowered peak worker RSS from 1,535 to 1,250 MiB at essentially unchanged runtime. Both exact approaches agreed with saved Cirq contributions to within 1.3 × 10⁻¹³ relative error. A sampled low-rank approximation of the largest product needed 503–504 of 512 directions for 1% error on the sample. We kept all directions. These checks cover slices 0 and 1 of 32,768 and leave the complete step-53 amplitude open.

### Can different slices share work at step 53?

We traced which cut bits feed each tensor and tested all 455 ways to vary three of the 15 bits. Varying bits 9, 10 and 11 together left 291 of 320 contractions unchanged. Those contractions account for 16.6% of the arithmetic on each subsequent slice. The largest multiplication still changes every time.

For one batch of eight slices, including preparation and scheduling, reuse took 11.02 s versus 12.38 s on the original and 11.11 s versus 12.02 s on the q43 edit. Peak worker RSS rose from 1,247 MiB to 1,375 and 1,379 MiB respectively. Halving the retained data from 260 to 132 MiB barely changed peak RSS. The timing of allocations matters as much as cache size here. All 16 complex contributions agreed with an independent Cirq replay within 1.07 × 10⁻¹³ relative error. These are single-worker offline results for one batch per circuit. The editor's planner is unchanged.

### Can we make the largest changing product cheaper?

Yes. On the same eight slices, the largest product applies a 512 × 512 matrix to 32,768 rows. Its two source tensors share an index with four possible values. Keeping that index open and applying the two tensors in 32-row tiles reduced the product from 8.59 to 3.22 billion complex multiply-adds. This keeps every term. The offline selector checks the dimensions and the cost of the two products before using this order.

| Step 53, eight slices | Cached baseline | Cached + tiled factors | Peak worker MiB, before / after |
|---|---:|---:|---:|
| Original | 9.75 s | 9.22 s | 1,381 / 1,376 |
| q43 edit | 9.67 s | 9.34 s | 1,381 / 1,374 |

Times average two executions per worker with a fresh cache each time. Adding preparation and planning once to the mean gives 11.19 → 10.57 s and 11.06 → 10.82 s. The maximum relative difference from Cirq was 1.31 × 10⁻¹³ or less over all 16 distinct contributions. This replay adds no new slice coverage.

We also checked all 12 feasible orders for attaching 16 fixed branches along the largest chain under a 24-index intermediate limit. The existing order tied for best modeled cost. The first changing branch needed all eight directions by a purity bound. Walsh and Pauli tests on two later branches found only repeats already explained by their cut bits. MacWilliams constraints from one- and two-index purities allowed both zero and substantial weight-three correlations. These diagnostics stayed outside the timed solver.

### When should recursive factorization stop?

An offline planner compared keeping a matrix intact with applying either child first, recursively. It examined 22 large products in each step-53 circuit. Charging the existing 64 work units per intermediate entry written picked the same two-factor product as before and kept the other 21 intact. The search added about 7 ms to planning. A separate three-operator control selected all three factors and matched a direct calculation.

| Eight slices, one worker | Original | q43 edit | Peak RSS MiB, original / edit |
|---|---:|---:|---:|
| Previous two-factor rule | 9.245 s | 9.163 s | 1,376 / 1,378 |
| Recursive planner | 9.244 s | 9.193 s | 1,377 / 1,376 |
| Recursive planner with a lower write cost | 12.123 s | 12.163 s | 1,368 / 1,369 |

Times average two executions with fresh caches. Adding setup once to the mean gives 10.71 / 10.65 s, 10.72 / 10.68 s and 13.60 / 13.65 s respectively. Pricing writes at 16 units split four products. The largest went from 3.22 to 2.28 billion multiply-adds, but the extra passes and smaller multiplications made the batch slower. All three routes agreed with the saved Cirq references within 1.31 × 10⁻¹³ relative error across 16 distinct contributions. The automatic choice broke even here. This test did not extend slice coverage or change editor dispatch.

### Does fusing the factor operations help?

The offline Apple silicon kernel packs the small factors in the order their indices are needed. Each 32-row tile passes directly between matrix multiplications without a separate intermediate transpose. The two-factor path uses 1.25 MiB for the input and intermediate tile together. We measured runtime and process RSS. Cache residency was not measured.

| Eight step-53 slices | Original, before → fused | q43 edit, before → fused | Fused peak RSS MiB, original / edit |
|---|---:|---:|---:|
| Planner choice, mean of two runs | 9.161 → 8.885 s | 9.101 → 8.909 s | 1,375 / 1,377 |
| Deeper splits, one run | 12.194 → 10.767 s | 12.184 → 10.730 s | 1,364 / 1,366 |

Including setup once, the planner choice took 10.59 → 10.28 s and 10.60 → 10.34 s. Switching the other 12 cut bits to one gave 8.93 and 8.98 s before setup. Across both eight-slice batches and both circuits, the largest relative discrepancy from Cirq was below 1.40 × 10⁻¹³. Each contribution is a partial sum for one output. These runs do not complete step 53.

The same cached tensor at node 503 has numerical rank 512 and entropy 8.26 bits grouped by input and output, versus rank 4 and 1.79 bits grouped by source branch. The edit gave 8.22 and 1.79 bits respectively. Here entropy is computed from the normalized squared singular values of this local tensor. The four shared bond values explain the low rank exactly. The entropy of the final measurement distribution remains unknown.

### Can the planner discover different tensor groupings?

The offline planner searched 22 large products, recursively comparing groups of up to 12 blocks after coarsening larger graphs. Each binary index shared between two groups doubles the upper bound on their separation rank. The calculation keeps every index value. At the largest product, a new rank-two cut needed more arithmetic than the existing rank-four split because its factors were uneven. Taking all three proposed changes slowed the original batch from 8.98 to 9.84 s. Keeping the earlier factorization when it requires fewer multiplies preserved that split and changed two other products.

| Step 53, eight contributions | Fused baseline → selected, including setup | Peak worker RSS MiB |
|---|---:|---:|
| Original, first batch | 10.28 → 10.17 s | 1,376 → 1,338 |
| q43 edit, first batch | 10.30 → 10.24 s | 1,377 → 1,338 |
| Original, second batch | 10.44 → 10.27 s | 1,376 → 1,334 |
| q43 edit, second batch | 10.36 → 10.38 s | 1,377 → 1,337 |

The first batch uses mean execution time from two repeats plus setup once. The second flips the other 12 slice bits and ran once. Planning added 13–15 ms. Peak memory fell consistently. Runtime differences are small. All 32 distinct contributions agreed with Cirq within 1.49 × 10⁻¹³ relative error. These batches replay existing references.

On a synthetic control the planner recovered independent four- and five-wire operators hidden by the original tree and shuffled axes. Median time across six trials fell from 38.19 to 9.72 ms and from 37.52 to 9.50 ms on two seeds. A direct Kronecker product checked both. This remains an offline experiment, with the full step-53 amplitude still open.

### Native contraction planning

The Rust planner now keeps the best price and split local while comparing partitions of a subset. It writes the winning pair to the tables once. Every candidate still gets priced in the same order, and the first split wins ties. A separate comparison on 320 rings and random networks found identical refinement decisions and trees.

On ARM64 macOS, the release-mode `sycamore_candidate_macs` test planned 48 trees at each of steps 36, 40, 44 and 45 with seed 42. Across six alternating runs per build, median process time including startup fell from 1.048 to 0.985 s (6%). Maximum peak RSS was 10.70 and 10.55 MiB respectively. All eight cost summaries matched. This measures planning only. At step 45, none of the 48 refined trees fit the 20-billion multiply-accumulate threshold.

### Where to search in the contraction tree

The native planner now tries two windows around expensive merges, then looks one level farther up and reserves the final window for the root if needed. A cheap final scalar product can hide a costly division between its branches. Each attempt still opens at most ten subtrees and keeps all index values. The planner continues to price a proposed order against the incumbent and the workspace bound.

Median uncut work in billions of complex multiply-accumulates, parent-only → wider search, over 48 matched starting trees per row and circuit. Lower is better.

| Step | Original, seed 42 | Edited, seed 311 |
|---|---:|---:|
| 36 | 1.82 → 1.79 | 1.99 → 1.89 |
| 40 | 11.50 → 10.59 | 10.62 → 9.76 |
| 44 | 16.47 → 14.37 | 15.16 → 14.31 |
| 45 | 760.65 → 656.17 | 557.94 → 524.19 |
| 49 | 69,307 → 55,688 | 40,103 → 37,953 |
| 53 | 449,844 → 402,532 | 450,338 → 368,214 |

The comparison used the `sycamore_candidate_macs` procedure extended to steps 49 and 53, with up to four refinement passes per tree. The held-out variant removed the first two-wire gate in each prefix's last coupled layer and changed the seed. This differs from the q43 edit in the sliced experiment above. The native test reproduced the four original depths. An 18-node ring with chords also escaped a local minimum.

Of 576 orders, 278 improved and 135 worsened. Eight entered the 20-billion threshold and two left it. Maximum intermediate rank increased on 31 orders and decreased on 23. No tree from step 45 onward met that threshold. These are operation counts for candidate trees, without slicing, execution or a claim of reduced peak memory.

## What remains open?

- **Choose reuse by cost.** For a large batch of nearby addresses, the Rust solver can group them into pages and retain contractions that depend only on unchanged bits. If that plan declines, it can price a single contraction with the varying output bits left open. Selecting cache locations jointly with a general batch partition remains an offline prototype. Before adopting it, compare against the existing cache across edited circuits, scattered addresses and worker counts. Charge planning time, intermediate storage and per-worker scratch space.
- **Check whether loop corrections converge.** On a 16-wire Sycamore patch at step 24, adding simple cycles through length six reduced relative amplitude error from 2.16% to 0.095% when the gates between columns were weakened. With the original gates, the same four-bit regions gave 42–107% error across two initializations. A small message residual alone cannot certify an amplitude. [Loop series expansions for tensor networks](https://arxiv.org/abs/2409.03108)
- **Choose a sampler for the requested shot count.** The gate-by-gate sampler follows independent sampled bit strings through the circuit. After a two-wire gate it keeps the other bits fixed, queries up to four prefix amplitudes and draws the two new bits in proportion to their squared magnitudes. On a calibrated 24-wire Sycamore patch at step 17 this took 22 ms for one shot, versus 2.82 s to prepare and sample the grouped state on one native worker. The grouped state can serve many draws cheaply. On a 20-wire patch at the same step, separate prefix lookups tied with Grouped at about 11 shots. Sharing lookups among 16 shots at a time moved the near tie to 128 shots. At step 33 the same batching strategy used more memory than Grouped. Both depth and batch size affect the crossover. [Runnable Rust experiment](../crates/quantsim_core/examples/gate_by_gate_sampling.rs) · [Bravyi, Gosset and Liu, Algorithm 2](https://doi.org/10.1103/PhysRevLett.128.220503)

  In a fresh comparison, 16 independent shots on the 24-wire, 17-step patch averaged 1.88 ms per shot with prefix sampling at 9.12 MiB peak RSS. Grouped took 192.61 ms per shot at 263.47 MiB. On the deeper 20-wire, 33-step patch, Grouped took 44.66 ms per shot at 23.38 MiB, while prefix sampling took 162.33 ms at 137.44 MiB. These are medians over three seeds on one native worker, with preparation included in the per-shot cost and the highest process RSS reported.

- **Reuse four amplitudes for two consecutive draws.** An experimental sampler pairs consecutive one-wire gates on distinct wires. It asks for the four amplitudes after the first gate, with all other bits fixed. It samples the first bit with the second held at its current value, applies the second gate’s 2 × 2 matrix to the two entries for the chosen first bit, then samples the second bit. This preserves the order of the two draws. On the calibrated 20-wire patch, step 33 contains 20 one-wire rotations. Their prefix contractions accounted for 74–75% of lookup time across three seeds. With 16 shots, pairing reduced time from 99.4 to 64.2 ms per shot and raised peak RSS from 115.7 to 125.0 MiB. The same change reduced time from 87.9 to 62.1 ms after reversing the wires and editing the fSim angles. In a separate sweep, pairing eight trajectories at a time used 57.1 MiB and took 82.8 ms per shot. All 288 shots in the matched six-case comparison reproduced the original seeded strings. Independent Cirq prefix states checked 6,144 conditional distributions at 8 and 12 wires. Maximum absolute probability error was 4.81 × 10⁻⁷ for both methods. The paired lookup remains experimental because each request can contain twice as many addresses.
  A matched rerun on fresh fixtures compared all three prefix strategies with the current Grouped sampler. For 16 shots on the 24-wire patch through step 17, Grouped took 217.32 ms per shot at 263.48 MiB peak RSS, ordinary batched prefix sampling took 1.87 ms at 8.94 MiB, and paired prefix sampling took 1.19 ms at 8.98 MiB. At 20 wires through step 33, Grouped took 30.00 ms at 23.31 MiB, versus 61.99 ms at 116.02 MiB for pairing. Limiting each paired request to the ordinary first gate’s address count brought that to 74.24 ms at 94.28 MiB. All three prefix strategies returned identical seeded shots in 291 comparisons. Cirq checked 6,048 conditional distributions on smaller original and edited patches, with a maximum absolute difference of 4.81 × 10⁻⁷.

  Counting addresses does not bound process memory. On the unedited 20-wire, 33-step patch, the three prefix strategies all peaked near 36.85 MiB of live Rust allocations during lookups. In a separate one-worker probe, replaying the order of tensor allocations and cache releases before numerical execution reduced mean absolute estimation error from 1.76 to 0.18 MiB across 877 block lookups using at least 1 MiB. The replay underestimated the measured heap by up to 1.11 MiB, so it remains an experimental estimate.

- **Carry definite bits through a sampling prefix.** The single-gate sampler drops a candidate output if no compatible input can reach it. Bits that agree across all remaining outputs can simplify later gates. For 16 independent shots on a calibrated 20-wire patch with eight ancillas controlling data-wire phases, the change reduced time from 1.63 to 1.37 ms per shot at 8.80 and 8.92 MiB peak RSS. The original 20-wire patch through step 33 stayed near 122 ms per shot for four shots. All 492 paired output words matched across five circuits. [Sampling API](solver-selection.md#sampling-from-prefix-amplitudes-in-rust)
- **Group updates by joint support.** The opt-in Rust `sample_joint` method groups up to four disjoint gates from one editor column. An fSim gate preserves the 00 and 11 probabilities and only mixes 01 with 10. A reversible gate has a unique output for each input. These constraints let the sampler query only the allowed joint outcomes, including their correlations. On a calibrated 20-wire patch at editor step 33, one gate per update took 185 ms per shot, two took 100 ms and four took 72 ms. Peak process memory for those groups was 34, 33 and 45 MiB, respectively. Changing group size can change the sequence for a fixed seed. [Rust API and example](solver-selection.md#sampling-from-prefix-amplitudes-in-rust)
- **Cancel disconnected factors in a conditional.** With a product input, sampled bits in disconnected components contribute the same factor to every candidate probability in a gate update. An experimental joint sampler reused the last conditional for matching bits in the touched components. On two independent eight-wire Sycamore patches it reduced 2.32 to 2.04 ms per shot. With one fSim coupling added midway, it reduced 4.16 to 3.93 ms. On the connected 20-wire patch through step 33 it took 96.15 versus 96.01 ms. Even keeping every previously seen conditional on that trace could avoid only 0.46% of lookup time for 16 independent shots. All 432 seeded outcomes matched. Cirq checked 3,478 conditionals, including 1,004 that reused probabilities across different spectator addresses.
- **Share prefix contractions across independent joint shots.** The opt-in Rust method `sample_joint_seeds` collects candidate outputs for several independently seeded shots at each gate group. The prefix solver can reuse tensors across different addresses, and each shot draws from its own normalized probabilities. On the original 20-wire patch through step 33, processing 16 shots together reduced median time from 93.91 to 54.31 ms per shot against batch width one, and peak RSS grew from 33.67 to 95.41 MiB. The current Grouped sampler took 29.98 ms per shot and 23.25 MiB. For one 16-shot seed block, deduplication removed only 140 of 6,732 requested addresses, but tensor merges in the Blocks evaluator fell from 96,688 to 30,729. The results reproduced 300 individually seeded serial shots across seven cases. Cirq checked all 3,809 conditional distributions on smaller patches with maximum absolute error 3.00 × 10⁻⁷. [Rust API](solver-selection.md#sampling-from-prefix-amplitudes-in-rust)
  On all 53 wires through editor step 32, four independent seeds gave identical words at batch widths one and four. Combining the shots reduced prefix calls from 1,129 to 304, but the actual Blocks matrix dimensions implied 52.54 billion complex products instead of 28.41 billion. Time per shot rose from 3.70 to 5.93 seconds and peak RSS from 156.30 to 200.56 MiB. Both four-shot runs at step 33 reached the 60-second time limit. The planner would need to compare the contraction work of separate and combined queries before choosing a batch size automatically.

- **Price groups of related output strings.** In a native experiment, splitting on one output bit sometimes fixed several others within each half. The planner compared the cost of contracting those smaller networks with the cost of the unsplit batch. At 53 wires through step 32, it reduced four-shot batches from 6.71 to 5.13 seconds per independent shot across two seed blocks. Peak process RSS rose from 186.27 to 198.14 MiB. One trajectory at a time remained fastest at 3.70 seconds per shot and 155.39 MiB. On the first seed block the planner accepted 28 splits, 22 at editor step 29. A Cirq/cotengra calculation independently checked 16 distinct full-width amplitudes on the accepted path. The largest relative L2 discrepancy was 5.98 × 10⁻¹⁵. Both four-shot builds reached the 60-second limit at step 33. The split is experimental.
  A follow-up tested whether the sampler should change how many independent shots share each lookup. The fastest fixed width on the training seeds also won on both fresh seed blocks for all four circuits. At 53 wires it was four shots together through step 25 and one at a time through step 32. At step 32 the calibration took 57.29 s. Using its per-column schedule took 3.46 s per shot at 161.05 MiB, compared with 3.51 s at 161.70 MiB for the best fixed width in the same traversal. Choosing widths while producing shots took 3.77 s at 197.17 MiB, compared with 3.83 s at 177.58 MiB for the existing sampling API, and was slower on all three other cases. All 80 held-out output words matched the fixed-width sampler. Cirq checked 5,620 conditional distributions on patches up to 20 wires, with maximum absolute probability error 3.60 × 10⁻⁷. Advancing the shots through each gate together while querying them individually reused an accepted contraction order in 523 of 900 cache lookups on the 53-wire prefix. Taking each shot through the whole prefix before starting the next had zero hits in 909 lookups on the same seed block.

  In a matched cache-on/cache-off test, keeping the gate traversal and all query widths fixed isolated the time saved by reusing contraction orders. With four shots on 53 wires, enabling reuse reduced median time per shot from 197 to 132 ms through step 25 and from 3.77 to 3.50 s through step 32. With 16 shots on 20 wires through step 33 it reduced 92.7 to 72.3 ms on the original and 102.6 to 82.3 ms after reversing wire labels and editing fSim angles. All four cases used one trajectory per amplitude lookup. Finishing each trajectory before starting the next yielded nearly identical times with the cache on and off.

  The public seeded joint sampler now keeps several small batches at the same prefix, with up to 16 trajectories together for narrow requests. Each lookup retains its original addresses. In a before/after release comparison with one trajectory per lookup, the 20-wire patch through step 33 went from 95.94 to 73.44 ms per shot (36.62 to 33.86 MiB peak RSS). The 53-wire prefix through step 32 went from 3.84 to 3.56 s (157.62 to 156.58 MiB). The existing Grouped sampler still took 30.50 ms and 23.48 MiB on the 20-wire case. On the edited patch at width four, the new traversal increased peak RSS from 55.08 to 65.20 MiB across two seeds. All 246 output words matched across eight configurations, including a separate 12-wire circuit with shuffled CX/CZ pairs and one-wire rotations. Cirq checked 2,535 conditional distributions, with maximum absolute probability error 1.38 × 10⁻⁷.

- **Reuse local probabilities while a wire remains separable.** Both public joint samplers now form the conditional distribution once for disjoint one-wire mixing gates whose inputs remain certified product factors. After a coupling loses that certificate, later mixing on those wires uses prefix amplitudes. On a 32-wire circuit with rotations on every wire and CX gates confined to three wires, 944 of 1,024 mixing draws used local probabilities. Across twelve fresh-process repeats, time per independent shot fell from 0.527 to 0.069 ms and peak RSS from 8.23 to 7.97 MiB. Grouped still took just 0.006 ms per shot. On the calibrated 53-wire prefix through editor step 32, all 108 qualifying draws occurred in the first column and time stayed near 3.51 s per shot. The original and optimized samplers agreed on all 214 timed output words and 198 serial draws. Cirq checked 3,994 conditional distributions on original, edited and spectator circuits, with maximum absolute probability error 2.79 × 10⁻⁸ for the local shortcut and 1.96 × 10⁻⁷ for its fallback.
- **Keep entanglement inside small connected groups.** The public joint samplers now use the Grouped engine for isolated components up to 12 wires and share up to 1 MiB of retained weight tables. At 53 wires through editor step 9, the largest component contained nine wires. In twelve matched runs the previous and new samplers took 2.354 and 0.033 ms per independent shot at 8.27 and 7.44 MiB peak RSS. Grouped took 0.022 ms per shot in the compact control. Through step 11 the interaction graph became connected and the new sampler took 1.612 ms versus 3.956 ms. At a 64 MiB grouped-buffer limit the compact control declined a 26-wire join requesting 1 GiB. At step 32 both sampling builds took about 3.5 s per shot. In a four-shot trace the new path served 281 mixing draws in columns 3, 5, 7 and 9. The other 741 draws after column 9 used prefix amplitudes. Cirq independently reproduced all 281 component laws with maximum absolute probability discrepancy 6.24 × 10⁻⁸. Smaller full-state checks also covered the handoff on a 16-wire circuit. All 278 seeded words across nine comparisons and 99 separately checked serial words matched.
  A three-way release comparison on the 24-wire patch through step 17 measured 173.19 ms per independent shot for Grouped, 20.55 ms for single-gate prefix sampling and 0.815 ms for the joint sampler, including setup for 16 shots. Peak process RSS was 263.44, 8.42 and 9.11 MiB respectively. On the 20-wire patch through step 33 the joint sampler won for one shot (93.90 versus 480.11 ms for Grouped), while Grouped won for 16 shots (30.24 versus 54.89 ms per shot and 23.33 versus 115.80 MiB). An independent contraction of the incoming complex factors also reproduced all 292 tested step-11 conditional distributions on original and edited 53-wire circuits within 2.83 × 10⁻⁸. The Python replay took 6.55–7.25 ms per shot for that layer alone after cancelling shared factors. This experiment remains outside automatic selection.
- **Sum over gate inputs at the first large join.** The joint sampler keeps the last independent complex states and contracts the nonzero rows of the remaining disjoint gates in that column. Each two-entry row adds one binary choice. On the 53-wire prefix through step 11, median time for 16 independent trajectories fell from 1.636 to 0.116 ms per shot, and maximum process RSS from 9.11 to 7.66 MiB. Reversing the wires and changing each exchange angle gave 1.628 to 0.118 ms per shot. The original single-shot time fell from 5.51 to 0.54 ms. Through step 13 the gain was smaller (5.99 to 4.67 ms per shot). On the deeper 20-wire patch through step 33 both builds took about 54 ms per shot. At 53 wires through step 32, both builds took about 3.49 s per shot. All 560 paired outputs matched across the main and deeper sweeps. An independent complex128 component contraction checked all 292 nontrivial joining-layer conditionals on the original and edited chip traces. Maximum absolute probability error was 1.04 × 10⁻⁷. A dense 14-wire regression also checks complex phases and the handoff after the column. [Sampling API and operating range](solver-selection.md#sampling-from-prefix-amplitudes-in-rust)
- **Carry input components through a change of measurement basis.** In a native sampling prototype, one-wire rotations after a disjoint joining layer update only the corresponding output rows. On the 53-wire circuit through step 13 this reduced time from 4.73 to 1.35 ms per independent shot, including preparation for 16 shots. Peak process RSS was 8.89 and 9.08 MiB. Across original and edited circuits, 848 candidate probabilities matched an independent component contraction within 1.78 × 10⁻¹⁵. On the 24-wire step-17 patch, expanding two 12-wire inputs increased time from 0.776 to 0.849 ms per shot. A separate trial left costly inputs in tensor form and recovered that loss. The prototype remains outside automatic selection.
- **Reuse the contraction tree across local rotations.** Both Rust joint samplers now keep a folded tensor network whenever the ordinary prefix planner has selected Blocks and another lookup follows within a run of one-wire gates. Each rotation invalidates the cached subtrees that depend on that wire. For 16 independent shots on the 53-wire prefix through step 13, time fell from 4.65 to 0.387 ms per shot at 8.89 and 8.86 MiB peak process RSS. On four coupled five-wire chains, time fell from 0.282 to 0.079 ms per shot. The original and edited chip and a dense 16-wire Cirq reference covered 5,206 candidate probabilities with maximum absolute difference 3.61 × 10⁻¹⁵. All 1,832 seeded outputs matched in the paired sweep. At full width through step 32, median one-shot time was 4.38 and 4.35 s. In a separate trajectory, steps 29 and 31 together accounted for 88% of prefix lookup time. [Sampling operating range](solver-selection.md#sampling-from-prefix-amplitudes-in-rust)
  On the 53-wire prefix through step 29, fixing the already sampled bits outside a four-wire window gave 2.29 s per shot versus 2.28 s with the existing sampler (two seeds). Peak RSS fell from 139 to 131 MiB on the original, but rose from 141 to 147 MiB after reversing the wires and editing the exchange angles. Increasing the whole-window search allowance by a factor of 64 also failed to admit the tree at that step. The fixed-window variant remains experimental.
- **Split a declined amplitude lookup before building a large state.** At physical gate 1,477 of the 53-wire circuit, looking up 16 possible outputs together triggered a 1 GiB grouped allocation. Fixing one output bit at a time returned all 16 complex amplitudes in one public API call in 6.34 s at 89.73 MiB process RSS. They matched two separate eight-address queries bit for bit. An independent contraction of all 16 amplitudes agreed to 1.19 × 10⁻²² in absolute amplitude and 1.09 × 10⁻¹⁵ in conditional probability. The split preserves candidate order, so a joint update still makes one draw. At gate 1,501 (wires 40–43), both halves also fit when each kept the usual contraction retry allowance. That lookup used 86.39 MiB peak RSS and matched both separately requested halves bit for bit.
- **Try local spin observables on a lattice.** Tindall and Fishman use messages between neighboring tensors to choose convenient coordinates for their shared indices. The resulting approximation to the surrounding network helped Tindall and colleagues estimate observables on IBM’s 127-qubit kicked Ising circuit. A comparable Quantsim test would vary the interaction strength and check a local magnetization against exact contractions at small widths. [Gauging tensor networks with belief propagation](https://arxiv.org/abs/2306.17837) · [Eagle kicked Ising experiment](https://doi.org/10.1103/PRXQuantum.5.010308)
- **Keep sampling as its own milestone.** On the 53-wire circuit the public joint sampler completed editor step 37 (1,510 gates) in 111.18 s at 168.81 MiB peak RSS with two gates per update. It reproduced the diagnostic sampler’s seeded output. A separate contraction checked the final gate’s conditional probabilities to within 1.0 × 10⁻¹⁵. For seed 9719, single-gate updates exceeded 120 s. Before splitting declined lookups, four-gate updates crossed the 320 MiB process threshold. With the split, one four-gate trial timed out at 120 s and 168.00 MiB. A fresh trial with a 210-second allowance produced a shot in 117.29 s at 144.56 MiB. The timings are close enough to the deadline that machine load matters. Full-depth sampling and the million-shot fidelity target remain open.
