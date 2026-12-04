# Accuracy of the frontier amplitude reference

December 4, 2026. The 8 MiB traversal with a preference for narrower near-ties returned real and imaginary components within one binary64 representable step of the correctly rounded reference for every requested address. Computing a Born probability from the two returned components took at most two representable steps from the correctly rounded probability. These properties apply to the six requested addresses on each of twelve fixtures. One query is repeated and both wire orders describe the same state, giving 30 distinct logical graph/address pairs. [Per-query measurements](frontier-accuracy.csv)

| Circuit, both graphs and orders | Upper bound on relative complex-amplitude error | Upper bound on relative probability error | Upper bound on absolute probability error |
|---|---:|---:|---:|
| 14 × 14, 228 wires | 1.49 × 10⁻¹⁶ | 3.23 × 10⁻¹⁶ | 2.16 × 10⁻⁸⁸ |
| 6 × 10 + 16 edges, seed 137, 160 wires | 1.55 × 10⁻¹⁶ | 2.04 × 10⁻¹⁶ | 1.19 × 10⁻⁷⁸ |
| 6 × 10 + 16 edges, seed 311, 160 wires | 1.70 × 10⁻¹⁶ | 4.01 × 10⁻¹⁶ | 4.62 × 10⁻⁷⁸ |

The probabilities span approximately 1.69 × 10⁻⁷⁵ to 1.34 × 10⁻⁶². Relative error gives a meaningful comparison at these scales. The upper bounds use the mathematical amplitudes and probabilities. Earlier tables compare the complex output to an already rounded complex reference, which measures a slightly different distance. The minimum-work and near-tie 8 MiB workers returned identical bytes on all twelve fixtures. [Matched traversal results](frontier-near-tie.csv)

## Checking the reference

These circuits prepare a uniform state, apply CZ and eighth-root phase gates, then apply a final Hadamard to every wire. Every amplitude has the exact form (a + bω + cω² + dω³)/2ⁿ for ω = exp(iπ/4) and four signed integers. The square reference obtains the integers by column-wise Walsh transforms. The perturbed reference groups path contributions by the CZ signs still pending in the authored logical ordering. On the square the checker verifies the full authored edge set against the rectangle and exterior before using the specialized column formula. [Reference implementations](grid_widths.py) · [Independent sign propagation](bench.py)

The checker directly enumerated every input and output on eight eight-qubit circuits. These include small grids, grids with an extra nonlocal edge, both complements, Clifford phases and odd eighth-root phases. Direct phase histograms agreed exactly with the general sign-propagation integers on all 2,048 addresses and with the column-transform integers on all 1,024 unperturbed addresses. The controls included 864 exact cancellations to zero. The exact probability intervals contained a total mass of one for each circuit.

For the wide runs the checker bounded √2 between adjacent dyadic rationals using integer square root. It used rational interval arithmetic for the real part, imaginary part and squared magnitude separately, refining until both endpoints rounded to the same binary64 value. This certifies the rounding given the integer coefficients. The ordinary high-precision Decimal conversion produced those same complex reference values on every query. The probability check compares the public binary64 calculation x² + y² with the algebraic Born probability, including all rounding in computing the squares and their sum. The error bounds in the CSV are rounded upward. [Checker and replay](frontier_accuracy.py)

This is evidence for indexed numerical readout on these graph-phase inputs. Full-state fidelity needs a norm bound across the full state. A VQE energy benchmark needs an energy reference for the same Hamiltonian, basis and active space, with sampling and solver convergence accounted for separately.

Replay from this directory with the guarded near8 worker built by the traversal benchmark and Python with NumPy. Its SHA-256 was `3e0d713744f41f240e93c88d0d3a40513052e57f450cb112f23da0a712d13347`.

```sh
python3 frontier_accuracy.py /tmp/qs-frontier-comparison/near8 /tmp/frontier-accuracy.csv
```
