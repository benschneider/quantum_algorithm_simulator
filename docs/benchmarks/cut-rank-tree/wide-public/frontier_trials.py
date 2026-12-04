"""Compare public graph-phase lookup on wider residuals under the 256 MiB guard."""

import argparse
import csv
from hashlib import sha256
import math
from pathlib import Path
import random
import struct
import tempfile

from bench import RESIDUALS, cases, fixture, linear_reference, normalized, run_one


def core_edges(kind, k):
    if kind.startswith("complement-"):
        omitted = set(core_edges(kind.removeprefix("complement-"), k))
        return [(a, b) for b in range(k) for a in range(b) if (a, b) not in omitted]
    path = [(q - 1, q) for q in range(1, k)]
    if kind in ("cycle", "pinned-cycle", "bare-cycle"):
        return [*path, (0, k - 1)]
    if kind == "path":
        return path
    if kind == "caterpillar":
        return [(q, q + 1) for q in range(0, k, 2)] + [
            (q, q + 2) for q in range(0, k - 2, 2)
        ]
    if kind == "ladder":
        return [(q, q + 1) for q in range(0, k, 2)] + [(q, q + 2) for q in range(k - 2)]
    if kind == "missing-edge":
        return [(a, b) for a in range(2) for b in range(2, k) if (a, b) != (0, 2)]
    if kind.startswith("grid") and kind[4:].isdigit():
        height = int(kind[4:])
        return [(q, q + 1) for q in range(k) if (q + 1) % height] + [
            (q, q + height) for q in range(k - height)
        ]
    if kind == "random":
        rng = random.Random(91823)
        return [(a, b) for b in range(k) for a in range(b) if rng.randrange(2)]
    raise ValueError(kind)


def wider(n, kind, k, order, *, reference=True):
    rng = random.Random(9084 + k)
    active = k + 2 if kind == "random" and k == 17 else n
    if kind in ("bare-cycle", "missing-edge"):
        active = k
    wires = list(range(n))
    if order == "shuffled":
        random.Random(7031).shuffle(wires)
    edges = core_edges(kind, k) + [(a, b) for a in range(k) for b in range(k, active)]
    phase = [rng.choice((1, 3, 5, 7)) for _ in range(active)]
    free = [kind != "pinned-cycle" or q not in (3, k // 2) for q in range(active)]
    gates = [f"H {q}" for q in wires[:active]]
    gates.extend(f"CZ {wires[a]} {wires[b]}" for a, b in edges)
    gates.extend(f"T {wires[i]}" for i, p in enumerate(phase) for _ in range(p))
    gates.extend(f"H {wires[i]}" for i, h in enumerate(free) if h)
    logical = [0, 1, 2**active - 1, rng.getrandbits(active), 1 << (active - 1), 1]
    addrs = [sum(((y >> i) & 1) << wires[i] for i in range(active)) for y in logical]
    # The reference sees unpermuted generator order and propagates CZ signs
    # across a linear cut. It never uses a supplied modular decomposition.
    refs = None
    if reference and (kind != "random" or k <= 17):
        rows = [0] * active
        for a, b in edges:
            rows[a] |= 1 << b
        refs = [
            normalized(linear_reference(rows, phase, free, y), active + sum(free))
            for y in logical
        ]
    return gates, addrs, refs


def fixtures(regression, supplemental=False):
    archive = [*cases(), *((160, kind, "shuffled") for kind in RESIDUALS)]
    archive.append((160, "joined-cycle10", "logical"))
    if supplemental:
        for n, name, order in archive:
            other = "logical" if order == "shuffled" else "shuffled"
            if (n, name, other) not in archive:
                gates, addrs, refs, *_ = fixture(n, name, other)
                yield (n, "archive/" + name, "", other), gates, addrs, refs
        for name in ("grid10", "complement-grid10"):
            for order in ("logical", "shuffled"):
                yield (160, name, 100, order), *wider(160, name, 100, order)
        return
    if regression:
        for n, name, order in archive:
            gates, addrs, refs, *_ = fixture(n, name, order)
            yield (n, "archive/" + name, "", order), gates, addrs, refs
    for n in (512, 1024, 2048):
        for order in ("logical", "shuffled"):
            yield (n, "bare-cycle", n, order), *wider(n, "bare-cycle", n, order)
    for name, width in [
        ("cycle", 11),
        ("cycle", 32),
        ("cycle", 96),
        ("path", 64),
        ("caterpillar", 48),
        ("ladder", 32),
        ("grid4", 40),
        ("grid5", 50),
        ("grid6", 60),
        ("complement-cycle", 32),
        ("complement-grid5", 50),
        ("complement-grid6", 60),
        ("bare-cycle", 160),
        ("pinned-cycle", 32),
        ("missing-edge", 16),
        ("random", 17),
        ("random", 64),
    ]:
        for order in ("logical", "shuffled"):
            yield (160, name, width, order), *wider(160, name, width, order)


def run(before, after, output, repeats, regression, adaptive=False, supplemental=False):
    archive = {}
    if adaptive:
        with Path(__file__).with_name("frontier.csv").open() as f:
            for row in csv.DictReader(f):
                if row["build"] == "after" and row["trial"] == "1":
                    key = (int(row["qubits"]), row["family"], row["core"], row["order"])
                    archive[key] = row
    permuted = {}
    with tempfile.TemporaryDirectory() as folder, output.open("w", newline="") as f:
        tmp = Path(folder)
        g, q, dest = [tmp / s for s in ("gates", "queries", "out")]
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            "qubits family core order gates queries trial build status route public_ms peak_MiB max_abs max_rel digest".split()
        )
        for case, gates, addresses, expected in fixtures(regression, supplemental):
            g.write_text("\n".join(gates))
            q.write_text("\n".join(map(str, addresses)))
            digests, statuses = {}, {}
            builds = [("before", before), ("after", after)]
            for trial in range(repeats):
                for label, exe in builds if trial % 2 == 0 else reversed(builds):
                    status, route, ms, _, rss, raw = run_one(exe, case[0], g, q, dest)
                    assert statuses.setdefault(label, (status, route)) == (
                        status,
                        route,
                    )
                    assert status in ("ok", "RSS guard", "heap guard"), (
                        case,
                        label,
                        status,
                    )
                    if label == "after":
                        _, kind, width, _ = case
                        guarded = (
                            not adaptive and kind in ("grid6", "complement-grid6")
                        ) or (
                            kind,
                            width,
                        ) == ("random", 64)
                        assert (status != "ok") == guarded, (case, status)
                    digest = absolute = relative = ""
                    if raw is not None:
                        assert expected is not None, (
                            case,
                            "dense negative unexpectedly admitted",
                        )
                        values = [complex(*z) for z in struct.iter_unpack("<dd", raw)]
                        assert len(values) == len(expected) and values[1] == values[-1]
                        errors = [abs(z - r) for z, r in zip(values, expected)]
                        absolute = max(errors)
                        relative = max(
                            (e / abs(z) for e, z in zip(errors, expected) if z),
                            default=0,
                        )
                        for error, ref in zip(errors, expected):
                            if ref == 0 and route == "CutRankTree":
                                assert error == 0, (case, route, error)
                            eps = 0.0 if route == "CutRankTree" else 1e-13
                            assert error <= max(
                                eps, 1e-11 * abs(ref), 4 * math.ulp(abs(ref))
                            ), (case, route, ref, error)
                        digest = sha256(raw).hexdigest()
                        assert digest == digests.setdefault(label, digest)
                    out.writerow(
                        [
                            *case,
                            len(gates),
                            len(addresses),
                            trial + 1,
                            label,
                            status,
                            route,
                            ms,
                            round(rss, 4),
                            absolute,
                            relative,
                            digest,
                        ]
                    )
                f.flush()
            if adaptive:
                n, name, width, order = case
                if not supplemental:
                    previous = archive[(n, name, str(width), order)]
                    assert statuses["before"] == (
                        previous["status"],
                        previous["route"],
                    ), case
                    assert digests.get("before", "") == previous["digest"], case
                if not name.startswith("archive/") and "after" in digests:
                    key = (n, name, width)
                    assert digests["after"] == permuted.setdefault(
                        key, digests["after"]
                    ), case
            if "before" in digests:
                assert "after" in digests
                if statuses["before"][1] == statuses["after"][1]:
                    assert digests["before"] == digests["after"], case
            print(*case, statuses, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("before", type=Path)
    p.add_argument("after", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--regression", action="store_true")
    p.add_argument(
        "--adaptive",
        action="store_true",
        help="require the new grid admissions and verify the baseline against frontier.csv",
    )
    p.add_argument(
        "--supplemental",
        action="store_true",
        help="mirror archive fixtures missing a wire order and run ten-boundary grid controls",
    )
    args = p.parse_args()
    run(
        args.before.resolve(),
        args.after.resolve(),
        args.output,
        args.repeats,
        args.regression,
        args.adaptive,
        args.supplemental,
    )
