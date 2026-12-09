"""Small dense-reference and input-integrity checks. Run with python3."""

import hashlib
import io
import json
import math
from pathlib import Path
import random
import statistics
import subprocess
import sys
import tempfile
import unittest

from xeb_score import score


def dense_probabilities():
    # Start in |00>, apply Ry(pi/3) on q0, CX(q0,q1), then X on q1.
    # Dense index = q0 + 2*q1; files list q0 first.
    c, s = math.cos(math.pi / 6), math.sin(math.pi / 6)
    state = [1, 0, 0, 0]
    state = [c * state[0] - s * state[1], s * state[0] + c * state[1],
             c * state[2] - s * state[3], s * state[2] + c * state[3]]
    state = [state[0], state[3], state[2], state[1]]
    state = [state[2], state[3], state[0], state[1]]
    return {format(i, "02b")[::-1]: abs(amplitude) ** 2 for i, amplitude in enumerate(state)}


class XebTest(unittest.TestCase):
    def test_cli_controls(self):
        probabilities = dense_probabilities()
        self.assertAlmostEqual(probabilities["01"], 0.75)
        self.assertAlmostEqual(probabilities["10"], 0.25)
        with tempfile.TemporaryDirectory() as directory:
            shots = Path(directory) / "shots.txt"
            refs = Path(directory) / "refs.tsv"
            for control, expectation in [("uniform", 0.0), ("ideal", 1.5)]:
                with self.subTest(control=control):
                    rng = random.Random(17)
                    count = 16_384
                    with shots.open("w", encoding="ascii") as out, refs.open("w", encoding="ascii") as ref:
                        for _ in range(count):
                            draw = rng.randrange(4)
                            # Analytic preparation sampler, independent of the dense amplitudes.
                            bits = format(draw, "02b") if control == "uniform" else ("10" if draw == 0 else "01")
                            out.write(f"{bits}\n")
                            ref.write(f"{bits}\t{probabilities[bits]:.17g}\n")
                    result = subprocess.run(
                        [sys.executable, str(Path(__file__).with_name("xeb_score.py")), str(shots),
                         str(refs), "--qubits", "2", "--expected-shots", str(count)],
                        capture_output=True, check=True, text=True,
                    )
                    report = json.loads(result.stdout)
                    self.assertEqual(report["shots_sha256_q0_first_lf"], hashlib.sha256(shots.read_bytes()).hexdigest())
                    self.assertLess(abs(report["linear_xeb"] - expectation), 4 * report["iid_standard_error"])
                    print(f"{control}: XEB {report['linear_xeb']:.8f}, SE {report['iid_standard_error']:.8f}")

    def test_repeated_shots_and_uncertainty(self):
        report = score(["01", "01", "10"], ["01 0.75", "01 0.75", "10 0.25"], 2, 3)
        values = [2, 2, 0]
        self.assertAlmostEqual(report["linear_xeb"], statistics.mean(values))
        se = statistics.stdev(values) / math.sqrt(3)
        self.assertAlmostEqual(report["iid_standard_error"], se)
        lower, upper = report["iid_normal_95_interval"]
        self.assertAlmostEqual(lower, statistics.mean(values) - 1.959963984540054 * se)
        self.assertAlmostEqual(upper, statistics.mean(values) + 1.959963984540054 * se)

    def test_bad_inputs(self):
        for shots, refs in [
            ("01\n10", "10 .75\n01 .25"), ("01", "01 .75"), ("01\n10", "01 .75"),
            ("01\n10\n01", "01 .75\n10 .25\n01 .75"), ("2\n10", "2 .75\n10 .25"),
            ("01\n10", "01 nan\n10 .25"), ("01\n10", "01 1.1\n10 .25"),
        ]:
            with self.subTest(shots=shots, refs=refs), self.assertRaises(ValueError):
                score(io.StringIO(shots), io.StringIO(refs), 2, 2)


if __name__ == "__main__":
    unittest.main()
