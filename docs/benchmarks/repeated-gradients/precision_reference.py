"""Higher-precision reference for the repeated-gradients fixtures (NumPy and mpmath).

Usage: python precision_reference.py WIDTH ANGLES_PATH 'H2_WEIGHTS' --digits 40
Outputs one whitespace-delimited row per input vector: energy then all derivatives.
"""

import argparse
from decimal import Decimal, getcontext
from pathlib import Path
import sys

import mpmath as mp
import numpy as np

D = Decimal


def sincos(angle):
    # Trigonometry uses guard digits. Decimal operations implement the statevector.
    t = mp.mpf(str(angle))
    return D(str(mp.sin(t))), D(str(mp.cos(t)))


def h2(angles, weights):
    # The state is cos(t/2)|01> + sin(t/2)|10> with q0 least significant.
    s, c = sincos(angles[0])
    w0, z0, z1, zz, xx, yy = weights
    return [w0 - zz + (z1 - z0) * c + (xx + yy) * s, -(z1 - z0) * s + (xx + yy) * c]


def halves(state, wire):
    # First dimension contains real and imaginary components, respectively.
    vec = state.reshape(2, -1, 2, 1 << wire)
    return vec[:, :, 0], vec[:, :, 1]


def ry(state, wire, s, c):
    lo, hi = halves(state, wire)
    lo[:], hi[:] = c * lo - s * hi, s * lo + c * hi


def phase(state, wire, s, c):
    _, (real, imag) = halves(state, wire)
    real[:], imag[:] = c * real - s * imag, s * real + c * imag


def window(n, start, end, centers, rotations, phases):
    """Dense adjoint in a causal cone, with one X and its right-hand ZZ per center."""
    width = end - start
    ids = np.arange(1 << width)
    negative = np.array([int(x & (x >> 1)).bit_count() % 2 != 0 for x in ids])
    psi = np.full((2, len(ids)), D(0))
    psi[0, 0] = D(1)
    inputs = []
    for layer in range(3):
        for wire in range(start, end):
            idx = layer * n + wire
            inputs.append(psi.copy())
            ry(psi, wire - start, *rotations[idx])
            phase(psi, wire - start, *phases[idx])
        psi[:, negative] *= -1
    dual = np.full_like(psi, D(0))
    for q in centers:
        bit = q - start
        dual += D.from_float(-0.7) * psi[:, ids ^ (1 << bit)]
        if q + 1 < n:
            sign = np.where(((ids ^ (ids >> 1)) >> bit) & 1, 1, -1)
            dual += psi * sign
    energy = (psi * dual).sum()
    g = [D(0)] * (3 * n)
    for layer in reversed(range(3)):
        dual[:, negative] *= -1
        for wire in reversed(range(start, end)):
            idx = layer * n + wire
            s, c = phases[idx]
            phase(dual, wire - start, -s, c)
            s, c = rotations[idx]
            ry(dual, wire - start, -s, c)
            # 2 Re <dual|(-i Y / 2)|input> in the input frame of the rotation.
            x0, x1 = halves(inputs.pop(), wire - start)
            b0, b1 = halves(dual, wire - start)
            g[idx] = (b1 * x0 - b0 * x1).sum()
    return [energy, *g]


def ising(angles, n, full=False):
    rotations = [sincos(v / 2) for v in angles]
    phases = [
        sincos(D.from_float(0.27 + 0.07 * q + 0.11 * layer))
        for layer in range(3)
        for q in range(n)
    ]
    if full or n <= 8:
        return window(n, 0, n, range(n), rotations, phases)
    values = [D(0)] * (1 + 3 * n)
    for q in range(n):
        # A commuting CZ layer adds at most one neighbor per side. Three layers
        # suffice to enclose the full causal past of both X_q and Z_q Z_(q+1).
        local = window(n, max(0, q - 3), min(n, q + 5), [q], rotations, phases)
        values = [a + b for a, b in zip(values, local)]
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", type=int, choices=[2, 8, 16])
    parser.add_argument("angles", type=Path)
    parser.add_argument("coefficients")
    parser.add_argument("--digits", type=int, default=40)
    parser.add_argument(
        "--check-shift",
        action="store_true",
        help="check one component of the first point by parameter shift",
    )
    args = parser.parse_args()
    assert args.digits >= 25
    getcontext().prec = args.digits
    mp.mp.dps = args.digits + 10
    weights = list(map(D.from_float, map(float, args.coefficients.split())))
    for i, line in enumerate(args.angles.read_text().splitlines()):
        angles = list(map(D.from_float, map(float, line.split())))
        assert len(angles) == (1 if args.width == 2 else 3 * args.width)

        def evaluate(point):
            return h2(point, weights) if args.width == 2 else ising(point, args.width)

        values = evaluate(angles)
        if i == 0 and args.check_shift:
            # Perturb an interior rotation in the middle layer on each chain.
            index = 0 if args.width == 2 else args.width + args.width // 2
            h = D(str(mp.pi)) / 2
            perturbed = angles[:]
            perturbed[index] = angles[index] + h
            plus = evaluate(perturbed)[0]
            perturbed[index] = angles[index] - h
            minus = evaluate(perturbed)[0]
            error = abs((plus - minus) / 2 - values[index + 1])
            assert error < D(10) ** (5 - args.digits), error
            print(f"shift error {error}", file=sys.stderr)
        print(*values, flush=True)


if __name__ == "__main__":
    main()
