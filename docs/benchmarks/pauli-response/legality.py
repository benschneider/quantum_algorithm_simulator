"""Compare factor schedules on mixed and shared-control Pauli responses."""

import csv
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import joins
import reachable
import slots

old = joins.cases


def cases():
    yield from old()
    yield from slots.cases()
    rng = random.Random(31719)
    for seed in range(18301, 18341):
        prog = reachable.mixed(rng.randrange(6, 13), rng.randrange(34, 49), seed)
        yield (
            f"hold-{seed}",
            prog,
            joins.np.array([joins.dense(prog, p) for p in joins.POINTS]),
        )
    for seed in (19319, 20107, 21319, 22123):
        for count, hubs in ((3, 1), (12, 2), (18, 3)):
            name, prog, expected = reachable.woven(
                count,
                hubs,
                seed,
                width=8,
                counts=[38] + [23] * (count - 1),
                heavy_last=True,
            )
            yield f"hold-{name}", prog, expected


def profile(workers, d):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["case", "method", "accepted", "reason", "work"])
    (d / "p").write_text("\n".join(" ".join(map(str, p)) for p in joins.POINTS))
    for name, prog, expected in cases():
        (d / "g").write_text(prog)
        for w in workers:
            proc = subprocess.run(
                [w, d / "g", d / "p"], capture_output=True, text=True, check=True
            )
            vals = proc.stdout.splitlines()[2:]
            if vals:
                got = joins.np.array(
                    [list(map(float, line.split()[1:])) for line in vals]
                )
                assert (
                    got.shape == expected.shape
                    and joins.np.max(abs(got - expected)) < 1e-10
                )
            parts = proc.stderr.split()
            if parts and parts[0] in ("work", "limit"):
                reason = "ok" if parts[0] == "work" else "limit"
                work = int(parts[1])
                assert (work <= 524288) == bool(vals)
            else:
                reason = "earlier" if vals else "other"
                work = ""
            out.writerow([name, Path(w).parent.name, int(bool(vals)), reason, work])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        if sys.argv[1] == "deltas":
            joins.cases = cases
            joins.deltas(*sys.argv[2:], Path(tmp))
        elif sys.argv[1] == "profile":
            profile(sys.argv[2:], Path(tmp))
        else:
            reachable.run(sys.argv[1:], Path(tmp), False, fixtures=cases)
