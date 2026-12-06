"""Reference minimum work for a linear sequence of residual tables."""

from collections import Counter
from functools import lru_cache
from pathlib import Path
import ast
import csv
import subprocess
import sys
import tempfile
from frontier_oracle import general
from factor_panel import save


@lru_cache(None)
def exact(masks, limit=64, group=True):
    multiplicities = Counter(masks)
    if group:
        masks = tuple(multiplicities)
    if not masks:
        return None
    if len(masks) > 16:
        return None
    all_ = (1 << len(masks)) - 1
    unions = [0] * (all_ + 1)
    for state in range(1, all_ + 1):
        i = state.bit_length() - 1
        unions[state] = unions[state ^ (1 << i)] | masks[i]

    @lru_cache(None)
    def solve(done):
        future = all_ ^ done
        if not future:
            return (0, 1, 1)
        active = unions[done] & unions[future]
        best = None
        for i, mask in enumerate(masks):
            if done >> i & 1:
                continue
            cost = 1 << (active | mask).bit_count()
            if cost > limit:
                continue
            rest = solve(done | (1 << i))
            if rest is None:
                continue
            copies = multiplicities[mask] if group else 1
            score = (
                rest[0] + copies * cost,
                max(rest[1], cost),
                max(rest[2], cost if copies > 1 else 1 << active.bit_count()),
            )
            if best is None or score < best:
                best = score
        return best

    return solve(0)


def extract(worker, path):
    r = subprocess.run([worker, path, "auto"], capture_output=True, timeout=30)
    scopes = []
    for line in r.stderr.decode().splitlines():
        if line.startswith("scopes,"):
            scopes = ast.literal_eval(line.split(",", 1)[1])
    if r.returncode and b"diagnostic stopped before fallback" not in r.stderr:
        r.check_returncode()
    return tuple(scopes)


def run(tmp, worker):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "seed",
            "shape",
            "scopes",
            "optimal",
            "peak",
            "lanes",
            "capped_optimal",
            "capped_peak",
            "capped_lanes",
        ]
    )
    for w in (32, 48):
        for seed in (1451, 1452, 1471, 1472):
            for shape in ("chain", "ladder", "tree", "ring", "matching"):
                g, a, _ = general(w, 8, shape, seed, 4096)
                path = Path(tmp) / "c"
                save(path, w, g, a)
                masks = extract(worker, path)
                out.writerow(
                    [
                        w,
                        seed,
                        shape,
                        str(masks),
                        *(exact(masks) or [""] * 3),
                        *(exact(masks, 16) or [""] * 3),
                    ]
                )


if __name__ == "__main__":
    import random

    rng = random.Random(478)
    for _ in range(200):
        masks = tuple(rng.randrange(1, 16) for _ in range(8))
        limit = rng.choice([4, 8, 16])
        a, b = exact(masks, limit), exact(masks, limit, False)
        assert (a and a[:2]) == (b and b[:2])
    with tempfile.TemporaryDirectory() as td:
        run(td, sys.argv[1])
