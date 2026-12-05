# Count the assignments a circuit can actually reach

5 December 2026 · Quantsim 0.4.5 development checkout based on d845f84 · macOS arm64 · Rust 1.99.1 · one native worker

A boundary with 18 binary choices has room for 262,144 combinations. In our 145-qubit shared-control experiment, at most **1,770 entries** were needed at any step. The rotations forbid many combinations. Several histories also give the same inputs to every remaining rotation. We can add their signed contributions and continue with one copy. This works even when different parts of a circuit share a quantum control.

## What changed

The [previous test](../hermitian/README.md) left 17 mixed circuits outside the planning limits of the opt-in Pauli measurement solver. We first tried the even-phase equation. If sⱼ selects the sine branch at rotation j and pⱼ is its generator phase in the input frame, the parity of the final phase is p₀ + Σⱼ(1+pⱼ)sⱼ modulo two. The cross terms all have a factor of two. Every allowed diagonal Pauli branch is Hermitian, so this expression must vanish. Adding this linear equation removed one free bit on all 17 cases. Two then qualified for enumeration. On 64 fresh cases, three previously successful plans failed after the change of basis. A smaller solution space can produce larger local tables. We left this equation in the experiment.

The [new fallback](../../../../crates/quantsim_core/src/core/pauli_response/contract/reachable.rs) works within the existing affine solution to the diagonal input constraint. Each factor reads three linear forms with offsets, specifying the selection bit, anticommutation and the sign from normal ordering. A commuting rotation has only the unchanged branch. An anticommuting one has a cosine branch and a signed sine branch. The planner processes the factors in order, creating entries only for allowed transitions. It does no numerical zero tests. The saved formula works across angle changes and includes all derivative contributions.

| Test set | Original | Add phase equation | Reachable in propagation order | Reachable in dependency order |
|---|---:|---:|---:|---:|
| Prior refusals, 17 | 0 | 2 | 17 | 17 |
| Fresh random mixed, 64 | 24 | 21 | 44 | 44 |
| Repeated blocks with one control, 11 layouts | 1 | 2 | 6 | 11 |
| Different blocks with 1–3 controls, 9 layouts | 3 | 3 | 3 | 9 |

Entries are successful plans. The final version preserves all 28 original successes and recovers 53 more across these 101 layouts. Sets include related instances and deliberately selected refusals. These counts describe this experiment. The 64 fresh circuits use 5–12 wires, 24–44 random Pauli rotations interspersed with Clifford gates and four shared parameters. The last family was generated after choosing the factor order. No circuit recognizer is involved.

## Why combining histories is exact

1. The solver has already propagated the gates and determined a product of scalar factors for each path. We group factors connected by dependencies between selections, using the anticommutation and phase forms. Within each connected component the original propagation order is retained. Physical gates stay in their authored order. All groups share the same global input constraints.
2. A [minimal span basis](../boundary/README.md) for the ordered forms gives each free coordinate a distinct first occurrence. The second and third forms of each factor depend only on selections in earlier factors of its component. Thus at most one new coordinate appears per rotation. The compiler checks this condition. Trying its two values covers both possibilities exactly once. If there is no new coordinate, the selection is already determined.
3. Each entry is the symbolic sum of products for legal partial assignments sharing a key. The key retains introduced coordinates that appear in any later form. Multiplying by the next factor extends each represented assignment. Forbidden branches emit no entry. On dropping a coordinate after its last use, equal keys have the same future factor values for every setting of the remaining coordinates. Distributivity allows their weights to be added. Induction gives the full constrained sum at the last cut. The two-bit phase handling and final sign check come from the [arithmetic compiler](../hermitian/README.md).
4. Only when all earlier contraction attempts have failed and enumeration is too large does the solver try this sweep. It caps the number of emitted entries **before merging** at 16,384 per layer and the sum of attempted transitions and merges at 524,288. These count different work from the dense table limits. Sorting, basis construction and previous failed attempts add overhead. Two layer buffers and the arithmetic plan contribute to process memory. A refusal returns no approximation. Public dimensions and explicit enumeration retain their earlier definitions.

## Where ordering matters

For the repeated blocks we prepare a shared wire in |+⟩ and attach its Z to every rotation axis. The two control sectors see opposite angles. The readout is the product of one Z per block. Blocks can be authored consecutively or interleaved because the controlled operations of different blocks commute. With 16 copies of the nine-wire seed 6150, the circuit has **145 wires, 432 rotations and 287 free coordinates**. In the interleaved propagation order the sparse sweep reached its 16,384-entry cap with only 15 coordinates introduced and still relevant at that layer. Grouping by dependencies gave the same profile for both layouts, with at most 18 coordinates within a step, 1,770 emitted entries and 243,506 transitions plus merges. The peaks are maxima over the sweep and may occur at different steps. The independent reference averages the two sector products. Multiplying the independently averaged block values would lose the shared correlation.

The final family uses 1, 4 or 12 different random six-wire blocks with Clifford inverses appended so the zero-angle signal is one. Each local parameter slot has a random nonempty subset of control wires determining its sign. We randomly interleave the blocks while preserving their internal order. The reference averages products of independent dense block values over all control sectors and applies the product rule to their derivatives. Small combined cases are also checked directly against dense full-state evolution. In the 75-wire instance there are 12 distinct blocks and eight control sectors. The solver keeps the shared constraints without explicitly splitting into control sectors.

| Recovered case | Free bits | Peak emitted entries | Build ms | Reuse µs | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|
| 6 wires, seed 6202 | 23 | 4,613 | 6.32 | 31.98 | 4.30 |
| 145 wires, consecutive blocks | 287 | 1,770 | 9.22 | 120.03 | 8.23 |
| 145 wires, interleaved | 287 | 1,770 | 8.60 | 120.31 | 8.32 |
| 75 wires, three controls, random order | 174 | 5,584 | 31.57 | 191.98 | 9.95 |

The [timed trials](trials.csv) use four fresh processes per method in rotating order. Each cycles through four bindings four times, including zero, small angles and larger angles. Reuse is the median after the first cycle, including the expectation and all four derivatives. The table shows medians across processes. Build includes all unsuccessful planning attempts. RSS is the whole native worker peak. The separate [propagation order](profile.csv) and [dependency order](grouped.csv) diagnostics report live coordinate counts including the current factor, emitted entries before merging and charged work. For a refusal the profile ends at the limit. These diagnostics are excluded from the timings.

Every accepted value and gradient was checked against dense evolution with tangent states or the independent sector average above. The largest absolute discrepancies were 1.78 × 10⁻¹⁴ for the value and 2.80 × 10⁻¹⁴ for a derivative. All originally accepted values and derivatives were bit-identical in the final version. The Rust regression uses a shared control across four six-wire blocks, checks both orders and compares every derivative with individual gate shifts. Structural exactness leaves ordinary binary64 rounding and underflow possible.

## Remaining cost

All 20 remaining refusals hit the entry limit. They have 7–12 wires, 31–44 rotations and 24–34 free coordinates. The median planning time to return a refusal rose from 4.06 to 6.90 ms, and median peak RSS from 2.53 to 6.99 MiB, taking the median of per-case medians. Dense state evolution is practical for these small circuits. The result concerns an opt-in path representation and a single Pauli expectation. It does not change the general simulator's dispatch, amplitudes or sampling. A useful next question is how many of the reachable prefixes can actually be completed. A backward compatibility check could reject more of them before the frontier fills.

An [allowance diagnostic](allowance.csv) temporarily removed the separate layer limit by setting MAX_ENTRIES to MAX_WORK in the grouped profile build. The work cap stayed fixed. Thirteen of the twenty finished, with peaks of 17,926–54,478 entries. Seven exceeded the cumulative work cap. The diagnostic is outside automatic selection. Processing smaller batches of prefixes could test how many of the thirteen fit the original layer limit, with work charged across all batches. That would trade some cross-batch merging for lower peak storage.

## Replay

Use separate copies and Cargo target directories with the [parent worker build instructions](../README.md). Build grouped from the current tree. Apply [base.patch](base.patch) for the previous planner, then [phase.patch](phase.patch) on top for the phase-only experiment. Apply [natural.patch](natural.patch) to the current tree for the propagation-order sweep. For separate diagnostic builds, apply [profile.patch](profile.patch) to the natural version or [grouped_profile.patch](grouped_profile.patch) to the grouped version. The script uses the folder names below for its regression assertions. Run from the parent benchmark directory.

```sh
python reachable.py /tmp/base/worker /tmp/phaseonly/worker /tmp/sparse/worker /tmp/grouped/worker > /tmp/trials.csv
python reachable.py profile /tmp/natural-profile/worker > /tmp/profile.csv
python reachable.py profile /tmp/grouped-profile/worker > /tmp/grouped.csv
python ../maxcut/check_wasm.py pauli_response
```

The [bounded batch experiment](../batches/README.md) tests the thirteen cases that needed more temporary entries. To replay the measurements here, first apply its [baseline patch](../batches/base.patch) in each disposable copy.
