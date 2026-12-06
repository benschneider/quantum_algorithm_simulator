"""Interleaved runs with frontier layouts measured outside the timer."""

import csv
import random
import subprocess
import sys
import tempfile
from pathlib import Path
from itertools import product
import numpy as np
from separator_wide import fixture, save


def cases(panel):
    if panel == "chain":
        for parts, seed, n in product([3, 4, 6, 8], [1411, 1412], [4096, 65536]):
            yield (6 * parts, parts, "chain", seed, n), fixture(parts, seed, n)
    else:
        from frontier_oracle import general, design

        for (w, parts), shape, seed, n in design(panel):
            yield (w, parts, shape, seed, n), general(w, parts, shape, seed, n)


def probe(worker, path):
    p = subprocess.run([worker, path, "auto"], capture_output=True, timeout=20)
    layout = [""] * 5
    frontier = [""] * 3
    for line in p.stderr.decode().splitlines():
        if line.startswith("layout,"):
            layout = line.split(",")[1:]
        if line.startswith("frontier,"):
            frontier = line.split(",")[1:]
    if p.returncode and b"diagnostic stopped before fallback" in p.stderr:
        return "declined", layout + frontier
    p.check_returncode()
    return p.stdout.split(b",", 1)[0].decode(), layout + frontier


def run(tmp, old, new, oldtrace, newtrace, panel):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "parts",
            "shape",
            "seed",
            "batch",
            "gates",
            "version",
            "rep",
            "route",
            "bits",
            "residual",
            "groups",
            "prep",
            "rank",
            "lanes",
            "products",
            "flat_products",
            "ms",
            "peak_MiB",
            "max_abs",
            "rel_l2",
            "max_rel",
        ]
    )
    fixtures = {}
    workers = {"old": old, "new": new}
    for k, (gates, addr, v) in cases(panel):
        path = Path(tmp) / "-".join(map(str, k))
        save(path, k[0], gates, addr)
        for version, trace in [("old", oldtrace), ("new", newtrace)]:
            route, meta = probe(trace, path)
            if route == "declined":
                out.writerow([*k, len(gates), version, "", route, *meta, *[""] * 5])
                continue
            fixtures[k, version] = (len(gates), path, v, route, meta)
    jobs = list(product(fixtures, range(5)))
    random.Random(913).shuffle(jobs)
    for (k, version), rep in jobs:
        count, path, v, expected, meta = fixtures[k, version]
        line, body = subprocess.check_output(
            [workers[version], path, "auto"], timeout=20
        ).split(b"\n", 1)
        route, t, rss = line.decode().split(",")
        assert route == expected
        x = np.frombuffer(body, dtype="<c16")
        assert x.shape == v.shape
        err = abs(v - x)
        rel_l2 = np.linalg.norm(err) / np.linalg.norm(v)
        max_rel = np.max(err[v != 0] / abs(v[v != 0]))
        assert np.max(err) < 1e-6
        if route in ("PartialPaths", "FactoredPaths", "ConstrainedPaths"):
            assert np.max(err) < 1e-13 and rel_l2 < 1e-12 and max_rel < 1e-8
        out.writerow(
            [
                *k,
                count,
                version,
                rep,
                route,
                *meta,
                float(t) * 1000,
                float(rss),
                np.max(err),
                rel_l2,
                max_rel,
            ]
        )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        run(tmp, *sys.argv[1:])
