"""Repeat the largest timing regression on the unchanged fallback."""

import sys
import tempfile
from compatibility import fixtures, measure

if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        cases = {
            k[:4]: v
            for k, v in fixtures(tmp, (1121,)).items()
            if (k[0], k[2], k[4]) == (16, "full-spread-4", "supported")
        }
        assert len(cases) == 1
        measure(*sys.argv[1:], cases, reps=31)
