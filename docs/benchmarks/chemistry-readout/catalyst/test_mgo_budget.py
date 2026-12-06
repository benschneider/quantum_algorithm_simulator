import subprocess
import sys
import unittest
from unittest.mock import patch

import mgo_budget as m


class BudgetTest(unittest.TestCase):
    def test_curves(self):
        from scipy.constants import physical_constants

        eh = physical_constants["Hartree energy in eV"][0]
        pts = [
            dict(charge=q, r_A=r, e=-274 + q * 0.1 + (r - (1.77 - 0.04 * q)) ** 2)
            for q in (0, -1)
            for r in m.GRID
        ]
        f = m.fit(pts, "e")
        self.assertAlmostEqual(f["anion_re_A"], 1.81)
        self.assertAlmostEqual(f["neutral_re_A"], 1.77)
        self.assertAlmostEqual(f["zpe_delta_eV"], 0.0)
        self.assertAlmostEqual(f["affinity_eV"], 0.1 * eh)
        self.assertAlmostEqual(f["vertical_eV"], (0.1 + 0.04**2) * eh)
        for p in pts:
            p["e"] = (p["r_A"] - 2.0) ** 2
        self.assertIsNone(m.fit(pts, "e"))

    def check_kill(self, key, cap):
        children = []
        popen = subprocess.Popen

        def launch(*args, **kwargs):
            p = popen(
                [sys.executable, "-c", "import time;time.sleep(5)"],
                stdout=subprocess.PIPE,
            )
            children.append(p)
            return p

        with (
            patch.object(m, key, cap),
            patch.object(subprocess, "Popen", side_effect=launch),
        ):
            with self.assertRaises(TimeoutError):
                m.calculate("unused", "unused", 7, [1.7])
        self.assertEqual(len(children), 2)
        self.assertTrue(
            all(p.returncode is not None and p.returncode != 0 for p in children)
        )

    def test_timeout(self):
        self.check_kill("SECONDS", 0.03)

    def test_rss(self):
        self.check_kill("LIMIT", 1)
