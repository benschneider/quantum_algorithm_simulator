# Sharing exact coefficients in a graph-phase contraction

**December 4, 2026.** We also tested an exact-value dictionary on the public wide tree readout. One hash-set entry stores both four-integer parity coefficients, with shared references to equal entries. On a 2,048-wire star this reduced peak RSS from 5.92 to 5.05 MiB, with six queries taking 6.720 ms versus 6.949 ms direct. On a 256-wire hierarchy with 96 addresses it increased time from 12.011 to 13.098 ms. Using the operation and its canonical child IDs as the lookup key can skip the integer multiplications entirely. That version took 1.997 and 6.587 ms on the same fixtures. The public tree solver uses this latter dictionary where the circuit guarantees repeated work. Exact-value interning remains a measured option for a memory-constrained coefficient table. [Public comparison including negative controls](../cut-rank-dd/README.md#sharing-identical-subtree-calculations--december-4-2026) · [Exact-value variant](tree_values.rs)

**December 3, 2026.** Many parity keys can carry the same exact coefficient. On 128-wire interleaved rank-four circuits, a dictionary reduced the peak working heap for coefficient tables from 98.0 to 29.9 KiB. Allowing a key to carry a power of ω as well as an ID brought it to 8.7 KiB. Neither representation reduced contraction time in this sweep. The current native evaluator caps the cut rank at ten, so even the largest measured working-heap saving was below 100 KiB. Retain inline values at that cap. [Native route](../../../crates/quantsim_core/src/core/compact/cut_rank.rs) · [Original full-state dictionary experiment](../cyclotomic/README.md)

| Circuit and wire order | Qubits | Four queries ms, inline / dictionary / unit dictionary | Peak working heap KiB, same order | Process RSS MiB, same order |
|---|---:|---|---|---|
| Rank-four graph, physical | 128 | 0.725 / 1.072 / 1.841 | 5.0 / 3.8 / 3.2 | 2.30 / 2.30 / 2.29 |
| Rank-four graph, interleaved | 128 | 11.329 / 16.920 / 27.992 | 98.0 / 29.9 / 8.7 | 4.06 / 3.93 / 3.93 |
| Rank-four graph, interleaved | 96 | 0.759 / 3.573 / 9.874 | 32.0 / 8.5 / 4.7 | 3.48 / 3.49 / 3.47 |
| Random graph, physical | 20 | 0.095 / 0.568 / 1.071 | 64.0 / 16.4 / 8.5 | 2.68 / 2.69 / 2.66 |
| Matching, separated pairs | 20 | 0.119 / 0.598 / 1.195 | 96.0 / 7.2 / 6.6 | 2.81 / 2.80 / 2.78 |
| Same matching, adjacent pairs | 20 | 0.004 / 0.011 / 0.019 | 0.19 / 0.57 / 0.57 | 1.96 / 1.98 / 1.97 |
| Matching without T, separated pairs | 20 | 0.114 / 0.544 / 1.009 | 96.0 / 6.6 / 6.6 | 2.81 / 2.78 / 2.80 |

Medians pool three fresh single-threaded Rust release processes on each of two seeds on Apple M1 Max. Each process times eight repetitions of the same four-query batch. All three kernels traverse the same precompiled incoming transitions in the same order. Time includes constructing, probing and discarding dictionaries at each layer. Compilation of the transition plan is outside timing and working-heap measurements. Whole-process RSS includes both compilation and the resident plan. Timings cover coefficient contraction and the returned exact numerators. Public query dispatch, plan compilation, normalization to floating point and sampling are outside this comparison. [Raw timings](trials.csv) · [Worker](lookup.rs)

### Distinct nonzero coefficients

Each coefficient is the four signed integers of a polynomial in ω = exp(iπ/4), with ω⁴ = −1 and the overall common normalization held separately. The plain dictionary interns one tuple per distinct coefficient in the layer. The unit dictionary stores the lexicographically largest representative of the eight signed rotations for ωᵏ times that tuple, plus a three-bit inverse rotation in the handle. Both keep 32-bit handles, one copy per stored value and a separate open-addressing array of IDs. The measured high-water mark includes both adjacent tables, handle and hash capacities, coefficient storage, and arbitrary-precision limbs. These data use i128 below 127 path bits and arbitrary-precision integers at 128, as in the public kernel.

| Middle cut, seed 42 and output zero | Parity keys | Nonzero | Distinct values | Distinct up to a unit |
|---|---:|---:|---:|---:|
| 128-wire interleaved rank-four graph | 256 | 256 | 4 | 2 |
| 20-wire random graph | 512 | 512 | 16 | 2 |
| 20-wire separated matching | 1,024 | 1,024 | 7 | 1 |
| Same matching without T | 1,024 | 1,024 | 1 | 1 |

The adjacent matching order shows why repeated coefficients alone do not establish a good dictionary crossover. Reordering the same circuit reduces the number of simultaneously live parity keys enough to make the inline tables smaller than the interner. These matching cases are structural controls; the public planner can already keep the independent pairs factored. [All 5,568 query-layer measurements](layers.csv)

Every method reproduced all four integer numerator components for every query on all 26 fixtures. References include independent four-bit Walsh factorization on the low-rank graphs, products of exact two-wire sums on the matchings, and direct path enumeration on the random graphs. The replay checks that canonicalization gives one representative and a reversible phase tag for all eight rotations of all 625 tuples with coefficients from −2 through 2, in both integer representations.

Replay on macOS with the repository’s native benchmark dependencies. The process memory meter uses macOS peak RSS and allocation guarding.

```sh
python3 docs/benchmarks/cut-rank-palette/run.py /tmp/cut-rank-palette
```
