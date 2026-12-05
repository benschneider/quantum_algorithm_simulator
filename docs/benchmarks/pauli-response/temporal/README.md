# Using intermediate parities for deep circuits

2026-12-05 · Follow-up to the [scrambled echo](../README.md). On the same 0.4.5 development checkout, the previous solver refused five of eight deeper echoes. Changing the basis of the binary solution space admits all eight. The change also reduces the initial MaxCut factors, although the complete contractions for the eight difficult terms still exceed the budget.

## The change of coordinates

Solving the input constraints gives a base assignment and an independent vector for each free column. A vector toggles its free column and the pivots required to maintain the constraints. Repeated rotations can produce many vectors with the same pivot correction. Using the original vectors makes a late pivot depend on all those earlier choices.

The [basis change](../../../../crates/quantsim_core/src/core/pauli_response/temporal.rs) groups free columns by their pivot correction and their commutation with the observable and every retained generator. For each group in time order, replace each vector except the last by its XOR with the next **original** vector. The common pivot correction cancels. Each resulting difference toggles just two occurrences. Their effects on commutation cancel outside the intervening interval. The transformation is triangular with ones on the diagonal, so it permutes the assignments bijectively. Phases and derivatives are calculated from the full transformed vectors. Grouping does not assume equal angles, equal parameter slots or identical Pauli signs.

The opt-in planner tries this basis when a group repeats and there are at least four free bits. On refusal it retries the original basis, then applies the existing enumeration rule. The scope and work caps per candidate are unchanged. Searching a second basis can add planning time. The first admitted basis is used without comparing evaluation costs. There is no change to the automatic circuit dispatcher.

## Moving windows

The preparation, scramble, inverse and readout are the same as the first echo. Walk along a connected chain of m edges. In each three-site window apply k pairs of noncommuting rotations, then advance one site. Each pulse has its own signed scale and uses one of eight shared parameter slots. This gives 2k(m−1) pulses. The 8,192-wire cases use different scramble seeds from the 4,096-wire cases. This constructed family keeps the spatial support of each window small while repeatedly revisiting the same interactions. The midpoint still has n/2 ebits across the two halves.

One native worker on macOS arm64, Rust 1.99.1. Medians over five fresh processes per build and workload, alternating build order. Each process evaluates 32 bindings (eight cycles of four vectors). Reuse includes the expectation, all eight derivatives and scratch allocation. The first cycle is excluded from reuse timing. Wall includes startup, parsing, planning, all 32 evaluations and output. RSS covers the worker. The independent reference and circuit generation are outside the timing. The baseline has the original constrained contraction from the previous echo study. A dash indicates refusal.

| Wires | Edges | Pairs per window | Free bits | Reuse before / after µs | Plan after ms | Wall after ms | RSS after MiB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | 64 | 1 | 62 | 4.00 / 4.17 | 3.05 | 22.81 | 19.83 |
| 4096 | 64 | 2 | 188 | 52.40 / 13.52 | 3.52 | 23.34 | 20.05 |
| 4096 | 64 | 3 | 314 | 595.54 / 25.00 | 4.18 | 24.75 | 20.19 |
| 4096 | 64 | 4 | 440 | — / 34.92 | 4.95 | 25.88 | 20.23 |
| 4096 | 32 | 8 | 464 | — / 37.75 | 4.75 | 25.87 | 20.25 |
| 4096 | 16 | 16 | 464 | — / 38.58 | 4.57 | 25.34 | 20.23 |
| 8192 | 64 | 4 | 440 | — / 35.27 | 8.44 | 42.00 | 36.62 |
| 8192 | 32 | 8 | 464 | — / 37.88 | 7.99 | 41.65 | 36.66 |

At three pulse pairs per window the plan drops from 47,558 to 3,583 nodes. Reuse improves by 23.8×. Wall falls from 44.01 to 24.75 ms and peak RSS from 22.19 to 20.19 MiB. At one pair both plans have 568 nodes and the measured times are similar. All 26 earlier [ordered](control-trials.csv) and [shuffled](control-shuffled.csv) cases retain their node counts and pass the same reference checks. See the [paired deep trials](trials.csv).

The [independent calculation](../windows.py) propagates the first-half observable forward through explicit 8×8 unitaries. After each window it traces out the departing site with the witness Pauli and divides by two, leaving a two-site operator. The final two-site trace gives the normalized echo. PyTorch differentiates these matrix operations. The largest absolute discrepancy across the [32 reference vectors](reference.csv) was 3.67e−15 for the expectation and 1.38e−14 for a derivative. The four parameter vectors include a small-angle vector with a substantial return signal as well as zero and two larger bindings. On 12 wires, full-state evolution with tangent vectors checks the spatial reference across two overlapping windows and nine bindings within 1.56e−13.

## Where MaxCut still fails

The [native probe](maxcut.csv) still refuses two terms of seed 809 and six of seed 1259. The [independent binary profile](scopes.csv) measures the rotation weight scopes without allocating their tables. The largest initial scope falls from 18–22 bits to 6–7. Even ignoring phase factors, eliminating in basis order produces scopes of 82–94. The lowest cumulative output cost among eight greedy degree/fill orders gives peak scopes of 22–25, above the 14-bit limit. These are properties of the tested schedules. The profile omits phase couplings and counts potential entries including zeros. It does not establish a lower bound for other schedules or representations.

In disposable probes, ordering by spatial wire histories, moving individual variables and rotating the elimination tree of the original parity network each left all eight terms unresolved. A useful next measurement is the number of structurally nonzero entries in intermediate factors. If most combinations are forbidden by commutation, a sparse join could reduce storage. Otherwise a different factorization or separator is needed. No complete objective is reported for either failing graph.

## Replay

Use the [parent build instructions](../README.md) to build the current worker in /tmp/response and parity worker in /tmp/parity. In a disposable copy of the same checkout apply [baseline.patch](baseline.patch) at the repository root and build the original worker in /tmp/original. Run from the parent directory.

```sh
python windows.py /tmp/original/worker /tmp/response/worker /tmp/window-reference.csv
python maxcut.py /tmp/parity/worker /tmp/response/worker
python maxcut.py /tmp/parity/worker profile
python ../maxcut/check_wasm.py pauli_response
```

The [Boolean support profile](../support/README.md) tests the proposed sparse join and links to the exact recovery using sequential assignments.
