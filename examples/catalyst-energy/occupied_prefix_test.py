"""Compare determinant-prefix compression with sequential complex-amplitude replay."""
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from full_circuit import Plan, circuit
from full_circuit_test import simulate
from occupied_prefix import occupied_prefix


class OccupiedPrefixTest(unittest.TestCase):
    def test_real_records_against_direct_replay(self):
        # First two filled orbitals and both spins; use a larger time for a
        # sensitive phase/sign check and include both control branches.
        root = Path(__file__).resolve().parent
        for name in ("II", "II-III"):
            original = root / "inputs" / f"{name}-highCD-cas6-fb-8e6o.txt"
            with self.subTest(name=name), TemporaryDirectory() as directory:
                rows = original.read_text().split("&END", 1)[1].strip().splitlines()
                occupied = []
                for row in rows:
                    if max(map(int, row.split()[1:])) > 2:
                        break
                    occupied.append(row)
                self.assertGreater(len(occupied), 1)
                path = Path(directory) / "input"
                path.write_text("&FCI NORB=3,NELEC=4,MS2=0,\n&END\n"
                                + "\n".join(occupied) + "\n0.31 3 1 0 0\n")
                self.check_quartets(path, 3, 4, 0)

    def check_quartets(self, path, n, electrons, ms2):
        p = Plan(n, electrons, ms2, 0, 1, 1, 1, 0.81)
        result = occupied_prefix(path, p)
        self.assertEqual(result["first_uncompressed_indices"], (3, 1, 0, 0))
        alpha = (1 << ((electrons + ms2) // 2)) - 1
        beta = (1 << ((electrons - ms2) // 2)) - 1
        determinant = alpha | beta << n
        state = np.zeros(1 << p.wires, dtype=complex)
        state[determinant << 1] = np.sqrt(.3)
        state[(determinant << 1) + 1] = 1j * np.sqrt(.7)
        ops = circuit(path, p, [{"operation": "controlled_evolution", "control": 0, "sweeps": 1}])
        full = simulate(islice(ops, result["primitive_gates_in_power"]), p.wires, state)
        compressed = simulate([result["equivalent_clock_gate"]], p.wires, state)
        np.testing.assert_allclose(full, compressed, rtol=0, atol=2e-12)

    def test_open_shell_and_one_body_terms(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "input"
            path.write_text("&FCI NORB=3,NELEC=5,MS2=1,\n&END\n"
                            "0.37 1 1 0 0\n0.29 2 1 0 0\n"
                            "0.18 2 1 2 1\n0.11 2 2 1 1\n"
                            "0.27 3 1 0 0\n")
            self.check_quartets(path, 3, 5, 1)

if __name__ == "__main__":
    unittest.main()
