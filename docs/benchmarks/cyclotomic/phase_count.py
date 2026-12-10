"""Research counter for indexed amplitudes of zero-input H/CX/eighth-phase circuits."""

import argparse
import cmath
import json
import math
import time
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

from phase_symmetry import symmetries, set_bits as bits


FACTOR_LIMIT_REASON = "research factor limit exceeded (16 binary indices)"


def prepare(circuit, allow_continuous=False):
    """Each H introduces one path bit. Solve the final wire equations over GF(2)."""
    n = circuit["num_qubits"]
    if circuit.get("initial_state") is not None or any(
        circuit.get("initial_preps") or []
    ):
        raise ValueError("requires the zero input")
    if n < 0:
        raise ValueError("negative width")
    wires = [0] * n
    hadamards = 0
    phases = []
    for op in (op for step in circuit["steps"] for op in step):
        if op.get("matrix") is not None:
            raise ValueError("custom matrices require a different solver")
        name, targets, params = op["id"], op["qubits"], op.get("params", [])
        if any(q < 0 or q >= n for q in targets) or len(set(targets)) != len(targets):
            raise ValueError("invalid wires")
        if name == "CX" and len(targets) == 2 and not params:
            a, b = targets
            wires[b] ^= wires[a]
        elif name == "H" and len(targets) == 1 and not params:
            (q,) = targets
            new = 1 << hadamards
            if wires[q]:
                phases.append((4, wires[q], new))
            wires[q] = new
            hadamards += 1
        elif (
            name == "ZPow"
            and len(targets) == 1
            and len(params) == 1
            and math.isfinite(params[0])
        ):
            weight = 4 * math.remainder(params[0], 2)
            if weight % 1 == 0:
                weight = int(weight) % 8
            elif not allow_continuous:
                raise ValueError("eight-phase counting requires a multiple of pi/4")
            phases.append((weight, wires[targets[0]], None))
        else:
            raise ValueError(f"unsupported operation {op}")

    pivots = {}
    checks = []
    for q, mask in enumerate(wires):
        rhs = 1 << q
        while mask:
            high = 1 << (mask.bit_length() - 1)
            if high not in pivots:
                pivots[high] = (mask ^ high, rhs)
                break
            rest, value = pivots[high]
            mask ^= high | rest
            rhs ^= value
        else:
            checks.append(rhs)

    # Substitute solved pivots, from lower to higher. A form is (free mask, output mask).
    resolved = {}

    def resolve(mask):
        free = output = 0
        for bit in bits(mask):
            m, o = resolved.get(bit, (bit, 0))
            free ^= m
            output ^= o
        return free, output

    for pivot, (rest, rhs) in sorted(pivots.items()):
        free, out = resolve(rest)
        resolved[pivot] = free, rhs ^ out

    terms = defaultdict(list)
    for k, a, b in phases:
        first = resolve(a)
        second = resolve(b) if b is not None else None
        if k and first != (0, 0) and second != (0, 0):
            scope = first[0] | (second[0] if second else 0)
            terms[scope].append((k, first, second))
    free = ((1 << hadamards) - 1) ^ sum(pivots)
    return n, hadamards, free, checks, terms


def elimination(scopes, free):
    """Choose the variable whose incident factors have the smallest combined scope."""
    scopes = set(scopes)
    schedule = []
    while free:
        adjacent = {bit: bit for bit in bits(free)}
        for mask in scopes:
            for bit in bits(mask):
                adjacent[bit] |= mask
        bit, union = min(
            adjacent.items(), key=lambda pair: (pair[1].bit_count(), pair[0])
        )
        if union.bit_count() > 16:
            raise ValueError(FACTOR_LIMIT_REASON)
        incident = sorted(mask for mask in scopes if mask & bit)
        scopes.difference_update(incident)
        scopes.add(union ^ bit)
        schedule.append((bit, union, incident))
        free ^= bit
    return schedule


def factors(groups, word, phase_units, dtype):
    tables = {}
    for mask, terms in groups.items():
        variables = list(bits(mask))
        entries = []
        for row in range(1 << len(variables)):
            assignment = sum(
                bit for i, bit in enumerate(reversed(variables)) if row >> i & 1
            )

            def parity(form):
                return (
                    (form[0] & assignment).bit_count() + (form[1] & word).bit_count()
                ) & 1

            phase = sum(
                k * parity(a) * (1 if b is None else parity(b)) for k, a, b in terms
            )
            entries.append(
                phase_units[
                    phase % 8 if isinstance(phase, int) else math.remainder(phase, 8)
                ]
            )
        tables[mask] = np.array(entries, dtype=dtype).reshape((2,) * len(variables))
    return tables


def contract(groups, schedule, word, phase_units, dtype, modulus=None):
    tables = factors(groups, word, phase_units, dtype)
    for bit, union, incident in schedule:
        axes = list(bits(union))
        product = np.ones((1,) * len(axes), dtype=dtype)
        for mask in incident:
            shape = tuple(2 if mask & axis else 1 for axis in axes)
            product = product * tables.pop(mask).reshape(shape)
            if modulus is not None:
                product %= modulus
        if incident:
            reduced = product.sum(axis=axes.index(bit))
        else:
            reduced = 2
        remaining = union ^ bit
        value = reduced * tables.get(remaining, 1)
        if modulus is not None:
            value %= modulus
        tables[remaining] = np.asarray(value, dtype=dtype)
    return tables.get(0, 1)


def counts(groups, schedule, word, free_count):
    # In base B > 2^free_count, the eight digits count paths by phase. Multiplication
    # modulo B^8-1 convolves the counts cyclically. Histories combined at a product
    # have disjoint eliminated bits, so no digit reaches B, even before wrapping.
    stride = free_count + 1
    units = [1 << (stride * r) for r in range(8)]
    packed = int(
        contract(groups, schedule, word, units, object, (1 << (8 * stride)) - 1)
    )
    return [(packed >> (r * stride)) & ((1 << stride) - 1) for r in range(8)]


def amplitude(bins, h):
    # Cancel opposite phases as integers, then convert the real and imaginary parts.
    a, b, c, d = (bins[r] - bins[r + 4] for r in range(4))

    def part(x, y):
        # Rationalize near cancellation using exact integer products, as in the
        # native Walsh readout. Scale the conjugate first for large path counts.
        if x * y < 0:
            e = max(x.bit_length(), y.bit_length())
            conjugate = 2 * float(Fraction(x, 1 << e)) - math.sqrt(2) * float(
                Fraction(y, 1 << e)
            )
            return float(Fraction(2 * x * x - y * y, 1 << (h // 2 + e))) / conjugate
        return float(Fraction(x, 1 << (h // 2))) + float(
            Fraction(y, 1 << (h // 2))
        ) / math.sqrt(2)

    norm = 1 / math.sqrt(2) if h % 2 else 1
    return norm * complex(part(a, b - d), part(c, b + d))


class PhaseRoots(dict):
    def __missing__(self, key):
        self[key] = cmath.rect(1, math.pi * key / 4)
        return self[key]


def compatible(n, word, checks, tests):
    if word < 0 or word.bit_length() > n:
        raise ValueError("invalid output")
    return not any((mask & word).bit_count() % 2 for mask in checks) and not any(
        ((mask & word).bit_count() % 2) ^ const for mask, const in tests
    )


def certify(circuit, words):
    """False proves zero. True leaves the amplitude for an ordinary solver."""
    n, _, free, checks, groups = prepare(circuit, allow_continuous=True)
    _, _, tests = symmetries(groups, free)
    return [compatible(n, word, checks, tests) for word in words]


def evaluate(circuit, words, *, floating=False, quotient=False, details=None):
    n, h, free, checks, groups = prepare(circuit, allow_continuous=floating)
    original_free = free.bit_count()
    tests = []
    if quotient:
        groups, free, tests = symmetries(groups, free)
    skipped = original_free - free.bit_count()
    schedule = None
    roots = PhaseRoots() if floating else None
    values = []
    for word in words:
        if not compatible(n, word, checks, tests):
            values.append(0j)
            continue
        if schedule is None:
            schedule = elimination(groups, free)
            if floating and free.bit_count() >= 1000:
                raise ValueError("floating control path count exceeds safe exponent")
        if floating:
            z = complex(contract(groups, schedule, word, roots, np.complex128))
            norm = 1 / math.sqrt(2) if h % 2 else 1
            values.append(
                complex(
                    math.ldexp(z.real, skipped - h // 2),
                    math.ldexp(z.imag, skipped - h // 2),
                )
                * norm
            )
        else:
            bins = counts(groups, schedule, word, free.bit_count())
            values.append(amplitude([v << skipped for v in bins], h))
    if details is not None:
        details.update(original_free=original_free, eliminated_by_symmetry=skipped)
    return (
        values,
        free.bit_count(),
        max((union.bit_count() for _, union, _ in schedule or ()), default=0),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("circuit", type=Path)
    parser.add_argument("addresses", type=Path)
    parser.add_argument(
        "--complex",
        action="store_true",
        help="use complex128 on the identical elimination order",
    )
    parser.add_argument(
        "--quotient",
        action="store_true",
        help="eliminate path translations that change only the sign",
    )
    args = parser.parse_args()
    circuit, words = (json.loads(p.read_text()) for p in (args.circuit, args.addresses))
    start = time.perf_counter()
    details = {}
    values, free, peak = evaluate(
        circuit, words, floating=args.complex, quotient=args.quotient, details=details
    )
    print(
        json.dumps(
            dict(
                amplitudes=[[v.real, v.imag] for v in values],
                seconds=time.perf_counter() - start,
                free_variables=free,
                peak_factor_bits=peak,
                **details,
                method="complex elimination" if args.complex else "eight-phase counter",
            )
        )
    )
