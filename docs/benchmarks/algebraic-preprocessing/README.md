# Boolean preprocessing of quantum path constraints

## 2026-12-03 research note

A fixed basis value on an output ancilla can create a genuine Boolean constraint on interfering paths. We tested whether deriving extra affine consequences with a Gröbner basis pays for itself. On the measured circuits, cheap propagation of two-variable constraints gave the same reduction in free variables as the Gröbner pass. The connected implication case benefited even though the input had no forced literals individually.

Each zero-input circuit applies H to every data wire, executes reversible CX and Toffoli gates into zero-initialized output ancillas, then applies H to the data again. For an output with data word y and ancilla word b the physical amplitude is

$$
2^{-d}\sum_{x:f(x)=b}(-1)^{x\cdot y}.
$$

Here d counts data wires. Each measured batch fixes b and varies y, so the preparation is reusable within the batch. Different b values generally require another preparation. The output is an exact signed integer numerator with denominator 2ᵈ. Measuring an amplitude preserves its sign and detects exact cancellation.

| Circuit family, 18 data wires | Ancillas | Assignments, affine / implications / Gröbner | Satisfying paths | Affine ms | Implications ms | Gröbner ms |
|---|---:|---:|---:|---:|---:|---:|
| Affine parities | 12 | 64 / 64 / 64 | 64 | 0.068 | 0.127 | 14.387 |
| Two-input products fixed to one | 6 | 262,144 / 64 / 64 | 64 | 0.746 | 0.106 | 15.898 |
| Connected implications | 23 | 262,144 / 4,096 / 4,096 | 85 | 1.128 | 0.212 | 139.274 |
| Mixed quadratic parities | 11 | 262,144 / 262,144 / 262,144 | 11,673 | 0.936 | 0.943 | 107.867 |

Times include lowering gate operands, preprocessing and all 32 requested amplitudes. Each cell is the median of seven single-process trials with rotating method order on an Apple M1 Max. Python, SymPy and NumPy were loaded before timing. The independent reference ran outside timing. These are implementation-specific measurements of the candidate preprocessing methods. Production dispatch, peak RSS and sampling were outside this experiment. [Per-stage measurements for 6, 12 and 18 data wires](trials.csv)

**What was compared.** All three methods cancel equal monomials with GF(2) row elimination, substitute the resulting affine pivots and check the original constraints on a bit-packed table of assignments. The implication variant converts each forbidden two-variable assignment into two directed literal implications. A path from one literal to its complement fixes that wire. The Gröbner variant computes a graded reverse lexicographic basis in SymPy over GF(2), including x²+x for each variable, then passes the linear consequences to the same downstream evaluator. This comparison measures the value of extracting linear information. Other uses of a triangular basis or a specialized Boolean polynomial implementation need separate measurements. [Boolean polynomial field equations](https://www.sciencedirect.com/science/article/pii/S0747717109000273) · [Implication graph construction](https://www.sciencedirect.com/science/article/abs/pii/0020019079900024)

**Why the connected case reduces.** Three observed ancillas impose a ⇒ b, b ⇒ c, and c ⇒ ¬a. Their conjunction forces a = 0. Additional cross-triple predicates connect adjacent triples. This eliminates six free wires at 18 data wires. Both preprocessors retain all 85 surviving paths, including their multiplicity and physical H phases. The three-wire quadratic control instead observes sums of products such as ab + bc. Neither preprocessor recovered a linear pivot in that fixture.

**Verification.** At three data wires, all 128 full-register amplitudes across the four circuits matched a dense integer statevector for every method. At six data wires, all 64 amplitudes at the chosen ancilla output of each circuit also matched dense evolution. At 12 and 18 data wires, an independent computational-path enumerator applied the concrete reversible gates and summed all final H signs for every requested amplitude. All 36 method/family/width cells passed exact numerator equality.

**Decision.** Keep the general Gröbner computation experimental. For circuit sections which already produce Boolean output constraints, the candidate worth testing natively is propagation on two-variable predicates, with affine-only execution for purely linear systems. Graph-phase terms which only change an assignment's phase do not create these predicates.

## Replay

The benchmark used Python 3, NumPy 2.3.5 and SymPy 1.13.1. The trajectory oracle uses NumPy's bitwise population count. From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 docs/benchmarks/algebraic-preprocessing/probe.py /tmp/boolean-path-trials.csv --repeats 7
```

## 2026-12-03 · Matched public lookup and bounded native hybrid

A native predicate lookup completed all 105 batches under the same 256 MiB guard and five-second deadline as the public `Circuit::amplitudes_prefix`. The public API completed 60 batches. In the other 45, the grouped plan requested an allocation that would cross the live-heap cap. The guard stopped the request before allocation. The benchmark-only hybrid completed those 45 batches and reached at most 2.75 MiB peak process RSS across the sweep. [Per-process trials](public-trials.csv)

The first four families reproduce the preceding experiment. Seed 121 preserves the authored circuit and queries; seeds 197 and 311 permute physical wire labels, shuffle commuting middle gates and choose new queries. An additional held-out family generates a different connected graph and different clause signs from each seed, preserving one planted satisfying path. Each fixture requests one amplitude, 32 data words at one ancilla word, and 32 data words at attainable but varying ancilla words.

| Circuit | Wires, data + ancilla | Ancilla words per 32 queries | Existing public ms | Hybrid ms | Hybrid route |
|---|---:|---:|---:|---:|---|
| Disjoint Toffoli products | 18 + 6 | 18–21 | 0.029–0.030 | 0.054–0.055 | Compact fallback |
| Connected mixed quadratics | 12 + 7 | 1 | 18.51–27.64 | 0.032–0.035 | Predicates |
| Connected mixed quadratics | 12 + 7 | 20–24 | 18.55–27.09 | 0.156–0.186 | Predicates |
| Connected implications | 18 + 23 | 1 | Heap cap | 0.058–0.060 | Predicates |
| Connected implications | 18 + 23 | 32 | Heap cap | 0.527–0.587 | Predicates |
| Seeded planted clauses | 18 + 24 | 1 | Heap cap | 0.087–0.819 | Predicates |
| Seeded planted clauses | 18 + 24 | 31–32 | Heap cap | 0.688–1.429 | Predicates |

Each range spans the three seed medians, with three fresh one-worker processes per cell on the M1 Max. Timings start from an authored circuit and basis indices. They include method selection, constraint lowering, grouping by output ancillas, solving, and constructing the returned complex numbers. Whole-process wall time and peak RSS are in the CSV. All workers use the gate-dominance allocator guard. For allocations of at least 1 MiB it checks prospective resident size as well as live heap, and completed workers independently report their high-water RSS. Parsing the fixture and writing the output file are outside the lookup timer. Public lookup uses the uncommitted core snapshot based on `18104c6`, including the cut-rank and Fourier paths. Public completions reported their actual `AmplitudeBatchMethod`. Guard failures report their initial plan only. The CSV includes the timed executable SHA-256. [Worker](public_lookup.rs) · [Driver and independent reference](public_trials.py)

**Admission experiment.** Starting with a grouped candidate, recognize a zero-input circuit with an initial H on each data wire, CX and CCNOT gates from data controls into ancillas, and exactly one final H on each of the same data wires. The native probe accepts single-operation steps, at most 18 data wires and 63 total wires. It estimates packed operations as ⌈2ᵈ / 64⌉ × (distinct ancilla words × gate count + query count), and admits when the estimated grouped amplitude entries exceed that value. This is an empirical cost estimate across different operations. The forced affine and implication variants use the same native lowering and exact signed numerators. The connected mixed-quadratic gain arises from evaluating only data paths even when propagation finds no extra linear pivot. [Native candidate](public_candidate.rs)

**Fallback cost and decision.** Pure Clifford batches and nearly all disjoint-product batches stayed on compact lookup. The standalone hybrid charges a plan to make its admission decision and calls the full public API on decline, so fallback plans twice. On 18-data-wire disjoint products with varied ancillas this added 24–26 µs. Forcing implication on those same queries cost 0.568–0.667 ms. A production trial is justified for connected predicate sections that would build large grouped factors. It should reuse the existing compact plan and inexpensive component estimates on decline. A default route for all reversible middles would regress the small-factor controls.

**Accuracy.** All 2,275 queried amplitudes had independent concrete-path numerators, including 407 negative and 1,276 exactly zero. Forced native predicate outputs were exact dyadic values. Every completed public or hybrid result reproduced the expected signed integer after multiplication by 2ᵈ and rounding. Maximum absolute floating-point difference from the oracle across all completed routes was 9.04 × 10⁻¹³. The experiment covers amplitude lookup; it does not exercise sampling or mutate the production dispatcher.

```sh
python3 docs/benchmarks/algebraic-preprocessing/public_trials.py /tmp/boolean-public.csv
```

### 2026-12-03 · Production decision and reversible circuits

The public batch now uses the existing compact plan to admit a bounded Boolean-path calculation. Between wire-local Hadamards, X, SWAP, CX and Toffoli implement a reversible map P on basis states. For a requested address, keep each input assignment whose mapped bits agree outside the final H wires. It contributes a sign given by the parity of the requested final-H bits against P's corresponding bits, with the input sign from any initial H on |1⟩. The sum of signed counts is multiplied by 2 raised to minus half the total number of uncancelled initial and final Hadamards. This also covers computed controls, data overwritten by the middle, unequal H layers and authored permutations. [Public implementation](../../../crates/quantsim_core/src/core/compact/predicate.rs)

Each machine word tracks 64 paths for one wire. Evaluate the circuit once per block of assignments, group requests by their measured bits, and use population counts for the signed sums. When multiple groups are requested, constant measured bits can reject an entire group for that block. The temporary wire array is 128 words. Compiled gates take four bytes each on this build, and query indexing uses space linear in the requested batch. The dispatcher considers up to 18 independent input-H bits on up to 128 wires. Its admission estimate compares possible grouped entries to blocks × (middle gates + queries × (measured wires + final-H wires + 1)), with a lower guard of 1,024 entries. All counts use saturating arithmetic where the batch size enters the estimate. If the grouped factors stay small, the existing plan runs directly. [Route and fallback](../../../crates/quantsim_core/src/core/compact/amplitude.rs)

| Fixture, 32 queries | Wires | Output ancilla words | Previous public ms | New public ms | New route |
|---|---:|---|---:|---:|---|
| Disjoint products | 24 | Varied | 0.029–0.030 | 0.034 | Compact |
| Mixed quadratics | 19 | Varied | 18.548–27.093 | 0.027–0.037 | Boolean paths |
| Implications | 41 | Shared | Heap guard | 0.408–0.444 | Boolean paths |
| Implications | 41 | Varied | Heap guard | 0.623–0.708 | Boolean paths |
| Planted clauses | 42 | Varied | Heap guard | 0.680–0.858 | Boolean paths |
| Chained ancillas controlling data | 36 | Varied | Resident-memory guard | 0.906–1.068 | Boolean paths |

Rows give the range of three seed medians, each from three fresh one-worker processes on an M1 Max under the same 256 MiB guard as the earlier comparison. Across the original 105 batches and 21 new chained cases, all 378 public runs completed and peak RSS reached 2.52 MiB. The previous public build completed 60 of 105 and 3 of 21 batches, respectively. The former implication-specific kernel reached 0.058–0.060 ms on shared-output 41-wire implications, faster than the production route on that workload. Its recognizer cannot follow an ancilla used as a control. Native lookup now handles both workloads with one representation. Disjoint products incurred approximately 4–5 µs of extra scanning on the varied-output control. [New timings](production-trials.csv) · [Chained circuits before](chained-before.csv) · [Chained circuits after](chained-after.csv)

The independent basis-path counts covered 2,730 amplitudes. All 1,755 amplitudes dispatched to Boolean paths matched exactly, including 452 negative and 446 zero values. The remaining 975 compact-route amplitudes agreed to 1.84 × 10⁻¹⁵ absolute. A separate 11-wire regression checks every one of the 2,048 amplitudes against dense evolution for an asymmetric pair of H layers, reuses signed product preparations, and moves a readout wire to bit 127. The ordinary compact sampler matched the grouped sampler for all 257 shots at each of three seeds. Unsupported edits, partial prefixes, malformed overlapping columns and an explicit complex input exercise fallback and diagnostics. [Regression tests](../../../crates/quantsim_core/tests/boolean_path_readout.rs)

As a timed near miss, inserting CX before the first H layer makes an H internal to a data-wire history. Its control is initially zero, preserving the independent trajectory answers. All nine edited public runs fell back to the ordinary compact solver on 12 wires. For 32 varied requests the before/after medians were 0.482/0.476 ms, and for the shared-output batch they were 0.480/0.502 ms. [Edited before](edited-before.csv) · [Edited after](edited-after.csv)

Replay the production and generalized workload checks on macOS. The existing driver's forced affine, implication and hybrid measurements remain available for the original gate family. Use the same driver with an archived pre-change worker for the pre-change chained measurements.

```sh
python3 docs/benchmarks/algebraic-preprocessing/public_trials.py /tmp/boolean-current.csv --public-only
python3 docs/benchmarks/algebraic-preprocessing/public_trials.py /tmp/boolean-chained.csv --chained
python3 docs/benchmarks/algebraic-preprocessing/public_trials.py /tmp/boolean-edited.csv --near-miss
```

## Output-constrained reversible circuits · December 4, 2026

For a reversible middle $P$, each output word $z$ has exactly one input $x=P^{-1}(z)$. A requested amplitude fixes every bit of $z$ outside the final H wires. Enumerating the remaining bits and applying $P^{-1}$ eliminates the measured constraints without constructing polynomials. Each surviving $x$ must satisfy its fixed input bits. Its contribution includes both the signed preparation and the final Hadamard character. The normalization uses the original input and output H counts in either direction. With zero final Hadamards there is just one preimage per output word.

The public planner compares word blocks times gate and query work in each direction. The inverse sweep runs once per distinct fixed output word, so a tightly grouped batch can choose a different direction from scattered addresses on the same circuit. At most 18 H bits are enumerated on the chosen side, on registers of up to 128 wires. The planner first excludes small interacting factors and permutations of a uniform product. It compares remaining path work with estimated **total grouped gate visits**, reusing the core's existing estimate. Using only the largest factor missed the balanced reversible case below. The gate-visit estimate alone overpredicted cost for a basis permutation of a uniform superposition, which preserves that product exactly. [Implementation](../../../crates/quantsim_core/src/core/compact/predicate.rs) · [Signed preparations, prefix edits and seeded shots](../../../crates/quantsim_core/tests/boolean_path_readout.rs)

| Reversible circuit and query layout | Wires | Input / output H | Previous ms | Current ms | Previous / current peak MiB | Current method |
|---|---:|---:|---:|---:|---:|---|
| Basis output, varied | 21 | 18 / 0 | 258.226 | 0.042 | 66.95 / 2.45 | BooleanPaths |
| Sparse output H, varied | 21 | 18 / 3 | 268.329 | 0.039 | 67.00 / 2.44 | BooleanPaths |
| Nine output H, varied | 21 | 18 / 9 | 281.933 | 0.063 | 67.00 / 2.44 | BooleanPaths |
| Wide input, varied | 25 | 22 / 3 | RSS guard | 0.042 | 130.88 / 2.44 | BooleanPaths |
| Balanced, varied | 17 | 14 / 14 | 18.460 | 0.116 | 6.95 / 2.40 | BooleanPaths |
| Near crossover, shared | 16 | 13 / 12 | 8.638 | 0.033 | 4.95 / 2.38 | BooleanPaths |
| Near crossover, varied | 16 | 13 / 12 | 8.820 | 0.095 | 4.98 / 2.41 | BooleanPaths |
| Uniform permutation, varied | 19 | 16 / 16 | 0.028 | 0.022 | 2.52 / 2.44 | Compact |
| Large disjoint batch, varied | 19 | 16 / 3 | 0.243 | 0.251 | 3.09 / 3.06 | Compact |
| Interior H, varied | 11 | 8 / 2 | 0.255 | 0.257 | 2.59 / 2.55 | Compact |

All previously completed rows in this table used the compact fallback. Each entry is the median of six fresh one-worker native processes on Apple M1 Max (two independently seeded gate orders, wire permutations and query sets, three runs apiece). Lookup time starts with the authored circuit and addresses in memory and includes public dispatch and returned amplitudes. Peak RSS covers the entire worker. A 256 MiB prospective allocation guard can stop a worker while reported RSS is lower. Each batch requests 32 addresses except the disjoint stress control, which requests 4,096. Expensive reference calculations run in a separate process from the measured worker. [All 228 trials and worker fingerprints](bidirectional-trials.csv) · [Fixtures and forward oracle](bidirectional.py)

The independent oracle follows every one of up to 2²² **forward** basis trajectories, filters on the actual fixed bits and sums their signed contributions. All 768 Boolean-route queried values matched the oracle's normalized binary64 output exactly. Over all 9,344 queries, including compact fallbacks, the largest absolute error was 8.05e-16. The Rust regression independently checks signed inputs through two or more packed output blocks, duplicates, a 21-input-H extension against scaled dense amplitudes, and a 128-shot seeded stream on the feasible 13-wire register.

For replay, build the public worker on either side of the change using the matching checkout, then run the same driver on macOS. The pre-change worker used the forward-only native Boolean evaluator (source SHA-256 `90ab5a9cb71e1576ea222c9e2d407de347e9438f4c2b66a6a9c1e25894d0d4a7`).

```sh
python3 docs/benchmarks/algebraic-preprocessing/bidirectional.py --build /tmp/boolean-before
python3 docs/benchmarks/algebraic-preprocessing/bidirectional.py --build /tmp/boolean-after
python3 docs/benchmarks/algebraic-preprocessing/bidirectional.py --before /tmp/boolean-before/worker --after /tmp/boolean-after/worker --output /tmp/boolean-trials.csv
```
