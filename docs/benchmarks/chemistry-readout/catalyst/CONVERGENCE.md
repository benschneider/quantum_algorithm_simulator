# What does a small gradient tell us?

2026-12-05 · Follow-up to the [signed-state variational search](VARIATIONAL.md). The first check uses the residual r = Hx − Ex of a normalized real state. If its norm is large and the angle gradient is small, the chosen parameters can be hiding descent directions. If the residual is small, the state can still be an excited eigenstate. We tested these separately. All new methods stay in research scripts and the local benchmark bridge.

## When the coordinates hide the residual

At the reference determinant every right sibling subtree on the path to the occupied leaf is empty. The residual has zero component at the occupied leaf and splits into disjoint blocks on these siblings. We set each empty subtree's angles to encode its normalized residual block. The incoming amplitude remains exactly zero. The parent angle derivative of energy now equals the signed projection of the residual onto that block's direction. The sum of squared parent derivatives therefore equals the squared residual norm. This identity applies at the single occupied reference. It uses the factor of two in the energy derivative and the half-angle in Ry. It requires no solution eigenvector.

[Results](convergence.csv) confirm an identical initial vector in all 20 cases and a ratio of gradient norm to residual norm of one within 1e−12. Before rebinding the median ratio was 0.0251 for four orbitals and 4.18e−13 for six. The benefit fades as the state evolves. A one-time rebind still needs 151 median calls at six orbitals and misses the minimum by up to 2.85e−6 hartree. This is a useful diagnostic of the initial stall. We did not adopt it as a search method.

## Which coordinates stay useful?

Median objective and gradient evaluations in the same L-BFGS-B search. Ten geometries per molecular space and five 128-component random projector targets per overlap. All methods start on the same physical state. Calls do not measure elapsed time.

| Coordinates | 4 orbitals | 6 orbitals | Initial overlap 0.99 | Initial overlap 0.1 |
|---|---:|---:|---:|---:|
| Depth-scaled Walsh tree | 13 | 20.5 | 13 | 125 |
| Depth-scaled Haar tree | 12.5 | 22.5 | 14 | 194 |
| Stereographic | 7 | 12 | 6 | 10 |
| Normalized amplitudes | 7 | 12 | 6 | 13 |

The first two methods evaluate Quantsim states and gradients during optimization. Haar analysis computes a normalized sum and difference for each sibling pair in linear work. At uniform tree angles, the scaled derivative at each node is half of its Haar difference vector. After Haar analysis, each angle initially changes just one physical component with derivative 1/2. The numerical check of that Jacobian action had worst component error 8.89e−16. The advantage is local. The worst Haar error on the low-overlap controls was 1.26e−11. The Walsh median here uses five seeds rather than the earlier three.

The last two methods are classical controls for problems where every real amplitude is freely adjustable. We optimize in NumPy, then encode the final vector and verify it through Quantsim. In [stereographic coordinates](https://www2.math.upenn.edu/~kirillov/MATH480-F07/frE.pdf), write q = z/4, D = 1 + qᵀq and x = (2/D − 1, 2q/D). The Jacobian Gram matrix is I/(4D²), so tangent scales stay equal at every finite z. The map omits the negative reference vector, which represents the same ray as the reference. The second control normalizes e₀ + z/2 and has one redundant parameter. Both start with the same tangent scale as the scaled tree. Both reached molecular errors under 4e−15 hartree. All four searches fail at zero overlap on the projector controls. Fully expressive vectors require exponential storage in the number of wires. The controls do not apply directly to circuits with tied parameters, gate constraints or a truncated state family. No chart became a default.

## When the residual itself is zero

Use an independent Gaussian vector orthogonal to the starting eigenstate. Build a trial space from successive Hamiltonian products with two-pass reorthogonalization, then minimize energy in that space. Compare with a span of independent Gaussian vectors at the same product budget. This is a classical [Krylov and Rayleigh–Ritz search](https://ir.cwi.nl/pub/4505/04505D.pdf). Quantsim prepares each proposed trial, which we score with a fresh product. We accept only a decrease greater than 1e−10 in the dimensionless test units. One baseline and one verification product are additional to the budget. For a unit direction y orthogonal to an exact eigenstate x, the second energy derivative along x cos(t) + y sin(t) at t = 0 is 2(yᵀHy − E). A lower trial witnesses negative curvature. Failure to find one gives no lower bound.

Counts are successful decreases out of ten cases per family, combining sizes 128 and 512 and five seeds per size. The operator has a known spectrum and a reflected eigenbasis that hides the lower state while preserving e₀. The starting energy is zero. For the flat family one eigenvalue is −1 and the rest zero. For broad and shallow families one eigenvalue is negative and the other nonstationary directions have positive eigenvalues up to one.

| Family | Krylov, 2 products | 8 | 16 | 32 | Independent random span, 32 |
|---|---:|---:|---:|---:|---:|
| Flat | 10 | 10 | 10 | 10 | 10 |
| Broad, minimum −0.25 | 0 | 10 | 10 | 10 | 0 |
| Shallow, minimum −0.001 | 0 | 0 | 3 | 10 | 0 |
| Unique ground state | 0 | 0 | 0 | 0 | 0 |
| Degenerate ground state | 0 | 0 | 0 | 0 | 0 |

At budget 32 the worst remaining shallow error is 0.000230, about 23% of the original gap. No false decreases were accepted in the 160 ground-control trials. These are repeated trials on 20 distinct ground-control fixtures. The flat case can terminate early because the Krylov space closes. Storage is proportional to state length times budget. A probe restricted to a symmetry sector cannot detect lower states outside it. An independent probe may also fall outside a constrained circuit family. Budget selection and the acceptance threshold need separate validation in a physical application.

## Reproduction

Use the environment and thread limits in [WATER.md](WATER.md). In this directory run each of `convergence.py`, `haar.py`, `chart.py` and `curvature.py` with Python, redirecting stdout to the corresponding CSV. Run `python summarize_convergence.py` to validate all panels. The recorded molecular runs reused the integrals from the first pilot. Checks include exact state preservation, shifted tree derivatives, Haar inversion, complex-step chart derivatives, chart metric at five radii, known spectra and independent trial energies. Raw [tree](haar.csv), [classical](chart.csv) and [probe](curvature.csv) results include failures. No new catalyst measurements or physical predictions were made.

The [storage follow-up](STREAMING.md) checks whether detection survives with a shorter history and measures peak memory on spin rings.
