"""Independent small-state checks of fermion signs, controlled gates and QPE readout."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from full_circuit import circuit, controlled_word, paulis, plan


def word_matrix(x, z, n):
    matrix = np.zeros((1 << n, 1 << n), complex)
    for i in range(1 << n):
        matrix[i ^ x, i] = 1j ** (x & z).bit_count() * (-1) ** (z & i).bit_count()
    return matrix


def simulate(gates, n, initial):
    state = initial.copy()
    addresses = np.arange(1 << n)
    for op in gates:
        q, *more = op["qubits"]
        bit = 1 << q
        one = addresses[(addresses & bit) != 0]
        zero = one ^ bit
        name = op["id"]
        if name == "H":
            state[zero], state[one] = (
                (state[zero] + state[one]) / np.sqrt(2),
                (state[zero] - state[one]) / np.sqrt(2),
            )
        elif name == "X":
            state[zero], state[one] = state[one], state[zero]
        elif name in ("ZPow", "CZPow"):
            if more:
                one = one[one & (1 << more[0]) != 0]
            state[one] *= np.exp(1j * np.pi * op["params"][0])
        elif name == "SWAP":
            b = 1 << more[0]
            a = one[one & b == 0]
            state[a], state[a ^ bit ^ b] = state[a ^ bit ^ b], state[a]
        elif name == "CX":
            state[one] = state[one ^ (1 << more[0])]
        else:
            raise ValueError(name)
    return state


class TestCircuit(unittest.TestCase):
    def test_controlled_paulis(self):
        rng = np.random.default_rng(7)
        initial = rng.normal(size=16) + 1j * rng.normal(size=16)
        theta = -0.378
        for x in range(8):
            for z in range(8):
                p = word_matrix(x, z, 3)
                actual = simulate(controlled_word(0, 1, x, z, theta), 4, initial)
                expected = initial.copy()
                expected[1::2] = (
                    np.cos(theta) * np.eye(8) + 1j * np.sin(theta) * p
                ) @ initial[1::2]
                np.testing.assert_allclose(actual, expected, atol=1e-12)

    def test_fcidump_spin_and_index_convention(self):
        # Independently build a many-body Hamiltonian from literal annihilation matrices.
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "test.FCIDUMP"
            path.write_text(
                "&FCI NORB=2,NELEC=2,MS2=0,\n&END\n"
                ".3 2 1 0 0\n.7 1 1 1 1\n.2 2 1 2 1\n-.4 2 1 1 1\n8 0 0 0 0\n"
            )
            actual = sum(a * word_matrix(x, z, 4) for x, z, a in paulis(path))
        ann = np.zeros((4, 16, 16))
        for q in range(4):
            for i in range(16):
                if i & (1 << q):
                    ann[q, i ^ (1 << q), i] = (-1) ** (i & ((1 << q) - 1)).bit_count()
        expected = np.zeros((16, 16))
        for s in (0, 2):
            for p, q in ((0, 1), (1, 0)):
                expected += 0.3 * ann[p + s].T @ ann[q + s]
            for spin in (0, 2):
                for p, q, r, a in np.ndindex((2, 2, 2, 2)):
                    if p == q == r == a == 0:
                        g = 0.7
                    elif p + q == r + a == 1:
                        g = 0.2
                    elif p + q + r + a == 1:
                        g = -0.4
                    else:
                        continue
                    expected += (
                        g
                        / 2
                        * ann[p + s].T
                        @ ann[r + spin].T
                        @ ann[a + spin]
                        @ ann[q + s]
                    )
        np.testing.assert_allclose(actual, expected, atol=1e-12)

    def test_published_operators_against_determinant_action(self):
        from sector_sweep import read_integrals, sector_matrix

        for name in ("II", "II-III"):
            path = Path(__file__).parent / "inputs" / f"{name}-highCD-cas6-fb-8e6o.txt"
            n, occupied, _, _, _, h, eri = read_integrals(path, exact=True)
            dets = [
                a | b << n
                for a in range(1 << n)
                if a.bit_count() == occupied
                for b in range(1 << n)
                if b.bit_count() == occupied
            ]
            address = {det: i for i, det in enumerate(dets)}
            words = {}
            for x, z, coeff in paulis(path):
                words[x, z] = words.get((x, z), 0.0) + coeff
            matrix = np.zeros((len(dets), len(dets)))
            for (x, z), coeff in words.items():
                factor = coeff * (1j ** (x & z).bit_count()).real
                for i, det in enumerate(dets):
                    j = address.get(det ^ x)
                    if j is not None:
                        matrix[j, i] += factor * (-1) ** (det & z).bit_count()
            reference = sector_matrix(h, eri, occupied)
            np.testing.assert_allclose(matrix, reference, rtol=0, atol=1e-10)

    def test_end_to_end_qpe(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "one.FCIDUMP"
            path.write_text(
                "&FCI NORB=1,NELEC=1,MS2=1,\n&END\n-.25 1 1 0 0\n-9 0 0 0 0\n"
            )
            p = plan(path, 0.001, bits=3, slices=1)
            initial = np.eye(1, 1 << p.wires, dtype=complex).ravel()
            final = simulate(circuit(path, p), p.wires, initial)
        histogram = (abs(final.reshape(-1, 1 << p.bits)) ** 2).sum(axis=0)
        # Negative phase -1/8 wraps to bin seven.
        expected = np.eye(8)[7]
        np.testing.assert_allclose(histogram, expected, atol=1e-12)
        self.assertAlmostEqual(p.constant - 2 * np.pi / (8 * p.time), -9.25)


if __name__ == "__main__":
    unittest.main()
