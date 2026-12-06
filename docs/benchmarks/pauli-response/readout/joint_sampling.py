"""Validate ideal-factor sampling with shared physical flips."""

import csv
import json
from pathlib import Path
import os
import subprocess
import sys
import tempfile
from joint import encoded, run, expand, physical, np


def sample(exe, n, gates, parities, angles, rate, count, report, budget):
    with tempfile.TemporaryDirectory() as d:
        g, m, p = [Path(d) / s for s in ("g", "m", "p")]
        g.write_text("\n".join([str(n), "Z0", *gates]))
        m.write_text("".join(" ".join(map(str, row)) + "\n" for row in parities))
        np.savetxt(p, angles)
        args = [exe, g, str(len(angles)), "sample", m, p, str(rate), str(count), report]
        args.append(str(budget))
        with tempfile.TemporaryFile(mode="w+t") as output:
            with subprocess.Popen(args, stdout=output) as proc:
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
                if proc.returncode:
                    raise subprocess.CalledProcessError(proc.returncode, args)
            rss = usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
            output.seek(0)
            metrics, *lines = output.read().splitlines()
        return list(map(int, metrics.split())), rss, lines


def fixtures():
    rng = np.random.default_rng(36302)
    for b in (0, 1):
        g, rows, _ = encoded(8, b)
        yield "encoded" + str(b), 8, g, rows, rng.uniform(-2, 2, len(g))
    for n in (4, 8, 12):
        for i in range(4):
            g = []
            for j in range(8):
                a, b = rng.choice(n, 2, replace=False)
                g.extend([f"H {a}", f"C {a} {b}", f"R {j % 3} 1 Y{a} X{b}"])
            rows = [
                list(map(int, rng.choice(n, rng.integers(1, n + 1), replace=False)))
                for _ in range(5)
            ]
            yield f"mixed{n}-{i}", n, g, rows, rng.uniform(-2, 2, 3)
    yield (
        "duplicates",
        12,
        [],
        [list(range(8)), list(range(4, 12)), list(range(8)), []],
        np.array([0.0]),
    )


def check(exe, budget):
    out.writerow(
        "case rate shots patterns exact_error tv max_error band digest".split()
    )
    count = 65536
    for label, n, g, rows, a in fixtures():
        groups, tables, _ = run(exe, n, g, rows, a[None])
        base = expand(groups, tables[0])
        for rate in (0, 0.01, 0.2, 0.5, 0.9, 1):
            met, _, lines = sample(exe, n, g, rows, a, rate, count, "hist", budget)
            freq = np.array(json.loads(lines[0])) / count
            ref = physical(n, g, rows, a, rate)
            pr = base.copy()
            for line in lines[1:]:
                mask, k = map(int, line.split())
                p = (1 - (1 - 2 * rate) ** k) / 2
                pr = (1 - p) * pr + p * pr[np.arange(len(pr)) ^ mask]
            err = np.max(abs(pr - ref))
            assert err < 1e-11
            delta = abs(ref - freq)
            # Bernstein per bin, union bound across all bins in sweep.
            bound = np.sqrt(2 * ref * np.maximum(0, 1 - ref) * 24 / count) + 16 / count
            assert np.all(delta <= bound)
            out.writerow(
                [
                    label,
                    rate,
                    count,
                    len(lines) - 1,
                    err,
                    delta.sum() / 2,
                    delta.max(),
                    np.max(delta / bound),
                    met[-1],
                ]
            )


def bench(exe):
    budgets = [0, 1 << 20]
    out.writerow(
        "width rate trial version shots build_ns prep_ns sample_ns digest rss_bytes lookup_bytes ideal_moments patterns noisy_groups largest_noisy".split()
    )
    for n in (32, 128):
        g, rows, _ = encoded(n, 0)
        a = np.random.default_rng(36303 + n).uniform(-2, 2, len(g))
        for rate in (0, 0.01, 0.5):
            seen = {}
            for trial in range(7):
                for j in range(len(budgets)):
                    k = (j + trial) % len(budgets)
                    count = 65536
                    met, rss, lines = sample(
                        exe, n, g, rows, a, rate, count, "bench", budgets[k]
                    )
                    assert seen.setdefault(k, met[-1]) == met[-1]
                    out.writerow(
                        [
                            n,
                            rate,
                            trial,
                            k,
                            count,
                            *met,
                            rss,
                            *map(int, lines[0].split()),
                        ]
                    )


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    exes = list(map(lambda p: Path(p).resolve(), sys.argv[2:]))
    if sys.argv[1] == "check":
        check(exes[0], int(sys.argv[3]))
    else:
        bench(exes[0])
