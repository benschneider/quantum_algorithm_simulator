import random
import unittest

from phase_count import amplitude, counts, elimination, evaluate, prepare


def op(name, *qs, k=1):
    return dict(id=name, qubits=list(qs), params=[k / 4] if name == "ZPow" else [])


def enumerate_paths(ops):
    # Independent explicit (basis word, phase) paths keep multiplicities, even at cancellation.
    paths = [(0, 0)]
    for gate in ops:
        name, qs = gate["id"], gate["qubits"]
        bit = 1 << qs[0]
        if name == "H":
            paths = [
                (w & ~bit | out, (r + (4 if out and w & bit else 0)) % 8)
                for w, r in paths
                for out in (0, bit)
            ]
        elif name == "CX":
            paths = [(w ^ (1 << qs[1]) if w & bit else w, r) for w, r in paths]
        else:
            k = int(4 * gate["params"][0])
            paths = [(w, (r + (k if w & bit else 0)) % 8) for w, r in paths]
    return paths


class CountingTests(unittest.TestCase):
    def test_every_bin(self):
        rng = random.Random(311)
        for _ in range(70):
            n = rng.randrange(2, 6)
            ops = []
            for _ in range(14):
                a, b = rng.sample(range(n), 2)
                ops.append(
                    rng.choice(
                        [
                            op("H", a),
                            op("CX", a, b),
                            op("ZPow", a, k=rng.randrange(-7, 9)),
                        ]
                    )
                )
            circuit = dict(num_qubits=n, steps=[[g] for g in ops])
            _, h, free, checks, groups = prepare(circuit)
            schedule = elimination(groups, free)
            reference = [[0] * 8 for _ in range(1 << n)]
            for word, phase in enumerate_paths(ops):
                reference[word][phase] += 1
            values, _, _ = evaluate(circuit, list(range(1 << n)))
            quotient, _, _ = evaluate(circuit, list(range(1 << n)), quotient=True)
            self.assertEqual(quotient, values)
            for word, bins in enumerate(reference):
                if any((mask & word).bit_count() % 2 for mask in checks):
                    self.assertEqual(bins, [0] * 8)
                else:
                    self.assertEqual(
                        counts(groups, schedule, word, free.bit_count()), bins
                    )
                self.assertEqual(values[word], amplitude(bins, h))

    def test_unbounded_counts_and_cancellation(self):
        n = 80
        layer = [op("H", q) for q in range(n)]
        values, free, peak = evaluate(
            dict(num_qubits=n, steps=[layer, layer]), [0, 1, (1 << n) - 1]
        )
        self.assertEqual((values, free, peak), ([1, 0, 0], n, 1))

    def test_signed_translation_through_internal_h(self):
        # The odd T on q1 restricts translations on that wire; multiple H on q0
        # introduce internal bilinear signs. Check complex and integer readouts.
        gates = [
            op("H", 0),
            op("H", 1),
            op("ZPow", 1),
            op("H", 0),
            op("CX", 0, 1),
            op("H", 0),
            op("H", 1),
            op("H", 0),
        ]
        circuit = dict(num_qubits=2, steps=[[g] for g in gates])
        ref, _, _ = evaluate(circuit, range(4))
        details = {}
        actual, _, _ = evaluate(circuit, range(4), quotient=True, details=details)
        self.assertGreater(details["eliminated_by_symmetry"], 0)
        self.assertEqual(actual, ref)
        floating, _, _ = evaluate(circuit, range(4), floating=True, quotient=True)
        self.assertLess(max(abs(a - b) for a, b in zip(floating, ref)), 1e-14)

    def test_near_cancelling_cyclotomic_value(self):
        # Powers of (1+sqrt(2)) give Pell solutions x^2 - 2*y^2 = +/-1.
        # x - y*sqrt(2) remains nonzero far below the roundoff of either term.
        x, y = 1, 0
        for _ in range(60):
            x, y = x + 2 * y, x + y
        bins = [x, 0, 0, y, 0, y, 0, 0]
        h = 192
        expected = (x * x - 2 * y * y) / (x + 2**0.5 * y) * 2 ** (-h // 2)
        z = amplitude(bins, h)
        self.assertAlmostEqual(z.real / expected, 1)
        self.assertEqual(z.imag, 0)

    def test_certified_zero_before_factor_limit(self):
        # The first 18 wires share an 18-bit parity term and local T rotations.
        # The last wire has HH and therefore must read zero.
        layer = [op("H", q) for q in range(19)]
        cx = [[op("CX", q, 0)] for q in range(1, 18)]
        circuit = dict(
            num_qubits=19,
            steps=[layer, [op("ZPow", q) for q in range(18)]]
            + cx
            + [[op("ZPow", 0)]]
            + cx[::-1]
            + [layer],
        )
        self.assertEqual(evaluate(circuit, [1 << 18], quotient=True)[0], [0j])
        with self.assertRaisesRegex(ValueError, "factor limit"):
            evaluate(circuit, [0], quotient=True)

    def test_changed_angles_and_broken_symmetry(self):
        import cmath
        import math

        # A three-site ring, with a different non-Clifford angle on every edge.
        # Sum directly over all eight inputs. Adding one on-site phase breaks
        # global complement symmetry and makes odd-parity outputs observable.
        angles = [(0, 1, 0.137), (1, 2, -0.391), (2, 0, 0.549)]
        layer = [op("H", q) for q in range(3)]
        steps = [layer]
        for a, b, theta in angles:
            steps.extend(
                [[op("CX", a, b)], [op("ZPow", b, k=4 * theta)], [op("CX", a, b)]]
            )
        for extra in (0, 0.173):
            circ = dict(
                num_qubits=3, steps=steps + [[op("ZPow", 0, k=4 * extra)], layer]
            )
            info = {}
            out, _, _ = evaluate(
                circ, range(8), floating=True, quotient=True, details=info
            )
            self.assertEqual(info["eliminated_by_symmetry"], int(extra == 0))
            for y in range(8):
                ref = 0j
                for x in range(8):
                    angle = extra * (x & 1) + sum(
                        theta * (((x >> a) ^ (x >> b)) & 1) for a, b, theta in angles
                    )
                    ref += (
                        (-1) ** ((x & y).bit_count())
                        * cmath.exp(1j * math.pi * angle)
                        / 8
                    )
                self.assertLess(abs(out[y] - ref), 5e-16)
            if extra:
                self.assertGreater(abs(out[1]), 1e-3)
            else:
                self.assertEqual(out[1], 0j)

    def test_unsupported_phase(self):
        with self.assertRaises(ValueError):
            evaluate(dict(num_qubits=1, steps=[[op("ZPow", 0, k=1.01)]]), [0])


if __name__ == "__main__":
    unittest.main()
