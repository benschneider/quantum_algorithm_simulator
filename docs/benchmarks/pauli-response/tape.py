"""Paired comparisons of arithmetic plans, including separate build and reuse."""

import csv
import os
import subprocess
from pathlib import Path
import sys
import tempfile

import boundary
import windows
from echo import bench, np


def cases():
    for m, seed, k in [
        (32, 311, 4),
        (32, 809, 4),
        (32, 1259, 4),
        (32, 2003, 3),
        (32, 2503, 3),
        (64, 2903, 2),
        (32, 311, 0),
        (32, 4001, 3),
        (64, 4003, 2),
    ]:
        program, b, scales = boundary.fixture(m, k, seed)
        points = list(boundary.POINTS) + [np.array([1.23, -0.18, 0.0, 0.43])]
        expected = np.array([boundary.values(b, scales, p) for p in points])
        for layout, prog in [
            ("given", program),
            ("clustered", boundary.cluster(program, b)[0]),
        ]:
            yield f"cross-{2 * m}-{seed}-{k}-{layout}", prog, points, expected
    for n, m, k, seed in [
        (4096, 64, 1, 311),
        (4096, 16, 16, 2003),
        (8192, 64, 4, 2503),
    ]:
        program, model, _ = windows.windows(n, m, k, seed)
        points = windows.POINTS + [windows.POINTS[1] * 0.2]
        expected = np.array([windows.reference(model, p, k) for p in points])
        yield f"echo-{n}-{seed}-{k}", program, points, expected


def run(workers, d, fixtures=cases, *, allow_signed_zero=False):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "case method trial nodes plan_ms batch_ms first_us reuse_us peak_MiB value_error gradient_error gradient_delta".split()
    )
    for name, prog, points, expected in fixtures():
        (d / "g").write_text(prog)
        (d / "p").write_text("\n".join(" ".join(map(str, p)) for p in points * 6))
        original = None
        declined = name == "cross-64-809-4-given"
        for trial in range(6):
            seq = workers[trial % len(workers) :] + workers[: trial % len(workers)]
            if trial >= 3:
                seq = seq[::-1]
            for worker in seq:
                batch_ns, rss, rows = bench.measure([worker, d / "g", d / "p"])
                nodes, paths, ns = map(int, rows[0][-3:])
                assert (paths == -1) == declined, (name, paths)
                first = us = ev = eg = delta = ""
                if not declined:
                    vals = np.array(rows[1:])
                    assert vals.shape == (24, expected.shape[1] + 1)
                    first = vals[0, 0] / 1000
                    us = np.median(vals[4:, 0]) / 1000
                    errors = abs(vals[:, 1:] - np.tile(expected, (6, 1)))
                    ev, eg = errors[:, 0].max(), errors[:, 1:].max()
                    assert ev < 1e-11 and eg < 1e-10
                    if original is None:
                        original = vals[:, 1:]
                    if allow_signed_zero:
                        assert (original[:, 0] == vals[:, 1]).all()
                    else:
                        assert (
                            original[:, 0].view("uint64") == vals[:, 1].view("uint64")
                        ).all()
                    delta = abs(vals[:, 2:] - original[:, 1:]).max()
                out.writerow(
                    [
                        name,
                        worker.parent.name,
                        trial,
                        nodes,
                        ns / 1e6,
                        batch_ns / 1e6,
                        first,
                        us,
                        rss,
                        ev,
                        eg,
                        delta,
                    ]
                )
                sys.stdout.flush()


def phases(worker, d):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "case retain trial reserve_us forward_us zero_us reverse_us release_us total_us".split()
    )
    for name, prog, points, expected in cases():
        if not name.startswith("cross-64-311-4"):
            break
        (d / "g").write_text(prog)
        (d / "p").write_text("\n".join(" ".join(map(str, p)) for p in points * 6))
        for trial in range(6):
            for keep in (trial % 2, 1 - trial % 2):
                env = os.environ.copy()
                env.pop("RETAIN", None)
                if keep:
                    env["RETAIN"] = "1"
                result = subprocess.run(
                    [worker, d / "g", d / "p"], capture_output=True, check=True, env=env
                )
                vals = np.array(
                    [
                        list(map(float, row.split()))
                        for row in result.stdout.splitlines()[2:]
                    ]
                )
                assert np.max(abs(vals[:, 1:] - np.tile(expected, (6, 1)))) < 1e-10
                parts = np.array(
                    [
                        list(map(int, line.split()))
                        for line in result.stderr.splitlines()
                    ]
                )
                assert parts.shape == (24, 5)
                us = parts[4:] / 1000
                out.writerow(
                    [
                        name,
                        keep,
                        trial,
                        *np.median(us, axis=0),
                        np.median(us.sum(axis=1)),
                    ]
                )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as t:
        if sys.argv[1] == "phases":
            phases(sys.argv[2], Path(t))
        else:
            run([Path(x) for x in sys.argv[1:]], Path(t))
