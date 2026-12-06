# Partial measurements can share independent contributions

5 December 2026 · experimental Quantsim core on a451a74 plus local changes · macOS arm64

On the same 128-wire circuit, the [phase-sensitive planner](PHASE.md) accepted all 128 outputs and declined 127. Losing one output removed a degree of freedom needed to separate the hidden pairs by an invertible change of basis. The new method projects each requested measurement onto the separate generator groups. When the projected measurements within each group commute, we can draw their outcomes independently across groups and XOR the contributions. Several latent outcomes may produce the same string. This construction requires no inverse from the requested outputs to the latent bits. It also avoids constructing a plan for the unrequested physical measurements.

## One circuit, different output requests

The [matched sweep](local_bench.csv) uses the same 128-wire circuit with 320 dense Pauli rotations and a fixed parameter vector. The input to the planner has no explicit encoding network or decoder. It requests the first k physical bits. The allowance is 4,096 computed moments and up to 1 MiB of lookup payload. Each run draws 65,536 shots with 1% independent physical readout flips. Entries are medians over seven fresh processes, alternating version order. Total includes planning, preparation and drawing packed shots with a digest. RSS is the whole-process peak including the diagnostic partition. Startup and parsing are excluded from runtime. The baseline is the saved local worker from the phase-sensitive study.

| Requested bits | Moments before → after | Build before → after | Total before → after | Peak RSS before → after |
|---:|---:|---:|---:|---:|
| 4 | 15 → 15 | 2.43 → 2.57 ms | 3.54 → 3.67 ms | 4.27 → 4.33 MiB |
| 8 | 255 → 192 | 33.87 → 0.52 ms | 36.18 → 17.34 ms | 10.03 → 3.92 MiB |
| 10 | 1,023 → 192 | 133.67 → 0.54 ms | 142.04 → 17.96 ms | 27.94 → 4.00 MiB |
| 13 | declined → 192 | — → 0.55 ms | — → 17.92 ms | — → 4.02 MiB |
| 32 | declined → 192 | — → 0.62 ms | — → 19.16 ms | — → 3.98 MiB |
| 64 | declined → 192 | — → 0.73 ms | — → 21.92 ms | — → 4.02 MiB |
| 127 | declined → 192 | — → 0.93 ms | — → 28.51 ms | — → 4.13 MiB |
| 128 | 192 → 192 | 0.84 → 0.86 ms | 28.43 → 28.48 ms | 4.02 → 3.98 MiB |

At ten outputs the total improves 7.91×. The 192 new moments are each local to a pair, explaining the much larger gain in construction time than the reduction in moment count alone. The sampling stage takes 17.28 ms versus 5.66 ms before, because it must combine more factors per shot. At eight outputs this stage takes 16.67 ms versus 1.62 ms before. A fixed-parameter workload with many more shots may prefer a single prepared output table. A useful follow-up is to combine factors by XOR convolution when the rank of their output masks is small. The four-bit case keeps the earlier plan and incurs a small planning overhead. The full-output plan is also unchanged. Both controls preserve their seeded digests. Different factor choices can change the stream while preserving the distribution.

## Recover independent groups in the presence of phases

Use the independent flip coordinates of the rotation generators in the input frame. Each coordinate axis is the flip of an original pivot generator. The reference zero state is the zero coordinate state. For a Pauli with flip in this span, its logical X mask gives the coordinates of its flip, its logical Z mask records dot products of its physical Z mask with the pivot flips, and its normal-order phase stays unchanged. This restriction is exact on the span. If a remaining measured flip lies outside it, the new candidate declines and the earlier method remains available.

The generator groups have independent flip spans and commute across groups. Their Z masks may still act on coordinates in other groups. For two pivots i and j in different groups, commutation gives zᵢ·xⱼ = zⱼ·xᵢ. Use this symmetric binary matrix as the adjacency matrix L of a product of CZ operations between logical axes in different groups. This is a change of coordinates in the simulator. The diagonal phase fixes zero. Conjugation sends a label (x,z,p) in normal order i^p X^x Z^z to (x,z+Lx,p+2q(x)), where q counts occupied edges modulo two. For any generator g in one group and pivot j in another, zᵍ·xⱼ = zⱼ·xᵍ. Expanding xᵍ in its own pivots shows that Lxᵍ cancels precisely its Z action outside its group. This includes dependent generators and generators with zero flip. The quantum evolution now factors over the logical groups.

Each requested observable is a product of local Pauli operators and a sign. If the local projections in a group commute, choose independent Hermitian pivots by binary elimination on their X and Z masks. Track the scalar phase during every multiplication, including the quadratic phase above. Each requested result is then an XOR of local pivot outcomes and a constant. The local pivots have an ordinary joint probability distribution because they commute. Evaluate their moments with the existing response compiler for that group's rotations. Independent draws and the XOR map recover the full requested distribution. Physical readout noise uses the original parity rows after reconstruction. Global commutation alone is insufficient for this procedure. The two Bell observables XX and ZZ anticommute on each individual wire. The local candidate declines and the previous method keeps their joint table.

The candidate is considered when changing the basis of the requested rows joined original generator groups. It must use strictly fewer computed moments than the previous plan and fit the budget. A failed candidate leaves the previous compiler available. This choice is a cost heuristic for construction. The limit of 511 combined labels and the individual contraction limits still apply. The procedure requires commuting local projections in every group, and a connected group can still require exponentially many moments. The public entry point is the opt-in LinearParityPlan::with_uniform. No change to automatic dispatch or amplitude evaluation.

## Independent checks

The [projected sweep](local_check.csv) has 96 cases across 16, 32, 64 and 128 wires, with and without a bridge. It uses single-bit requests and overlapping three-wire parity requests. An initial CZ chain dresses the input frame and final X shifts test affine signs. For each case the withheld logical encoder identifies the projected distribution of every pair or coupled block. A deterministic parameter point fixes each factor's constant shift. The XOR of these shifts must reproduce the global offset. Every entry agrees with logical Qulacs over eight points within 1.34 × 10⁻¹⁵. At 16 wires three points also compare every output probability against the physical Qulacs circuit, within 8.00 × 10⁻¹⁵. The physical verifier sums over omitted outputs. These are deliberately structured cases.

On [192 mixed circuits](local_mixed.csv) the total falls from 1,567 to 1,562 moments, with maximum physical discrepancy 9.44 × 10⁻¹⁶. The prior 40-case full encoded sweep and 76-case hidden bridge sweep reproduce their verification CSVs byte for byte, including the 14-bit budget declines. For the [128-wire samples](local_shots.csv), requests have 13, 64 or 127 overlapping parities, one true coupling, both scalar and lookup sampling, and noise rates of zero or 1%. All 1,632 signed means fall within conservative Bernstein bands at 65,536 shots, with maximum absolute discrepancy 0.0194 and maximum fraction of the band 0.715. Native and WebAssembly tests include a dressed five-wire circuit with four adjacent parity requests, verifying all probabilities with just five moments. The Bell incompatibility control remains in place.

## Reproduce

Use the [worker build](../reference/README.md#reproduce) and environment from the [uniform study](UNIFORM.md#reproduce). The baseline builder disables the local candidate in a temporary copy.

```sh
"$PY" "$p/build_prephase.py" "$d/oldlocal" prelocal
"$QPY" "$p/latent_local.py" "$d/worker" check
"$QPY" "$p/latent_local.py" "$d/worker" shots
"$QPY" "$p/latent_local.py" "$d/worker" bench "$d/oldlocal/worker"
"$QPY" "$p/latent_uniform.py" "$d/worker" mixed
```

The [combined output table](OUTPUT.md) reduces the repeated sampling cost when the output rank is small.
