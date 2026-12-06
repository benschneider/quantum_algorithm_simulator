# How the same starting state can give very different searches

2026-12-05 · The [first pilot](WATER.md) prepared the answer after diagonalization. This experiment starts all searches at the same Hartree–Fock determinant. Quantsim evaluates the signed state and its angle derivatives. PySCF supplies the molecular Hamiltonian. SciPy L-BFGS-B chooses angles. Exact diagonalization happens after all searches for each Hamiltonian and supplies the score. No reference eigenvector enters the optimization.

## Why some angles do nothing

A conditional rotation changes amplitudes only within its own subtree. If the incoming amplitude is zero, its derivative is zero. A single occupied leaf only gives the optimizer first-order access to the branches along its path. A small gradient there can hide a substantial error. This is a property of the coordinates even when the tree can represent every real normalized vector.

At a node with incoming amplitude p, the two normalized child states have disjoint support. The derivative with respect to its angle has squared length p²/4. Derivatives of different nodes are orthogonal. Disjoint nodes have disjoint support, and for nested nodes the inner product contains that of a normalized child state with its own derivative, which vanishes. Thus the local metric on the angles is diagonal. This is a derivation for this real tree, with no novelty claim.

A Walsh–Hadamard basis change maps the reference determinant to uniform amplitudes in tree coordinates. The physical state stays the same because the transform is reversed before applying the Hamiltonian. At depth d starting from zero at the root, each incoming amplitude is 2^(−d/2). Scaling angle increments by 2^(d/2) makes all initial derivative lengths equal. This fixed scaling gives no guarantee far from the starting point. A single Householder reflection can also map the reference to a uniform vector. Its application costs linear work, while the Walsh transform uses N log N work on N amplitudes. Both avoid a dense transform in the objective. The Hamiltonian itself is stored densely in this pilot.

## Molecular panel

Ten geometries per space. For each method the entries are median objective evaluations and worst absolute energy error in hartree. Each evaluation calculates the energy and its gradient. These counts do not measure wall time.

| Coordinates | 4 orbitals, calls | Worst error | 6 orbitals, calls | Worst error |
|---|---:|---:|---:|---:|
| Determinant basis | 4 | 2.95e−4 | 1 | 8.12e−4 |
| Walsh | 26 | 4.74e−15 | 120 | 2.00e−14 |
| Walsh with depth scaling | 13 | 6.04e−16 | 20.5 | 1.72e−15 |
| Reflection with depth scaling | 20.5 | 1.30e−15 | 37 | 1.71e−15 |

For scaled Walsh the largest physical eigenvector residual was 2.39e−8 hartree and the largest norm in padding was 1.78e−9. Energy agreement near machine precision is specific to these small Hamiltonians. All have 36 or 400 physical configurations padded to 64 or 512 with uncoupled states at one hartree above the initial energy. Each method uses the same 200-iteration limit and tolerances. The angles are fully expressive, with N−1 parameters for N real amplitudes. This is a simulator and optimization diagnostic, with exponential scaling in register width.

## Independent controls

For a 128-component random target t, use H = −ttᵀ, with known minimum −1. Three seeds at each initial overlap. At overlap 0.99 both scaled methods need 13 median calls. At overlap 0.1 scaled Walsh needs 162 and the reflection 130, both reaching energy errors below 1.2e−14. At exactly zero overlap every method stops at an excited eigenstate with energy error one and negligible residual. Neither a small gradient nor a small residual certifies a ground state. Testing a second start or a curvature direction is a useful next check. The control has a degenerate excited space and is deliberately adversarial.

## Implementation and reproduction

The public `RyPreparation::ideal_pullback_into` propagates a parent amplitude down and a weighted sum back up. One visit per branch gives the weighted sum and every angle derivative without a Jacobian or heap scratch. It supports zero-amplitude branches. It applies to the ideal real tree. The Walsh and reflection experiments stay in the benchmark. No simulator defaults changed.

Use the environment from [WATER.md](WATER.md). Run `python variational.py > variational.csv`, `python variational_control.py > variational_control.csv`, and `python summarize_variational.py`. The recorded [molecular search](variational.csv) reuses the previously generated integrals. The [random controls](variational_control.csv) use seeds 311–313. The summary validates full panel coverage. At an off-reference test point in each space and mode, we checked every derivative using the difference of state vectors shifted by ±π divided by four, contracted with fixed amplitude weights. Worst discrepancy was 1.39e−17. Additional Rust tests check shifted derivatives on arbitrary weights, including zero and nearly zero angles. The benchmark checks the fast Walsh transform against a dense transform at both molecular widths.

The [convergence diagnostics](CONVERGENCE.md) distinguish hidden gradients from stationary excited states.
