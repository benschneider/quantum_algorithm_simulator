"""Compare frontier traversal policies and scratch allowances on identical lookups."""

import argparse
import csv
import os
from hashlib import sha256
from pathlib import Path
import re
import shutil
import struct
import subprocess
import tempfile

from bench import build, run_one
from native_trials import THREADS
from frontier_trials import wider
from grid_perturbations import couplings, fixture, logical_rows, reference, SEEDS
from grid_widths import grid_reference

ARMS = ("greedy4", "greedy8", "order4", "order8")
NEAR_ARMS = ("near4", "near8")


def build_workers(sources, out, trace):
    """Compile the same release worker for each traversal and scratch allowance."""
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as folder:
        for mode, source in sources:
            core = Path(folder) / mode
            shutil.copytree(source, core, ignore=shutil.ignore_patterns("target"))
            path = core / "src/core/compact/cut_tree/frontier.rs"
            code, starts = re.subn(
                r"(?m)^const FRONTIER_STARTS: usize = \d+;$",
                f"const FRONTIER_STARTS: usize = {1 if mode == 'greedy' else 4};",
                path.read_text(),
            )
            # The historical single-start source predates the start-count constant.
            assert starts == 1 or (mode == "greedy" and starts == 0), path
            if trace:
                signature = "pub(super) fn parity_sums(&self, address: &BasisIndex) -> [Coeff; 2] {"
                assert code.count(signature) == 1
                code = code.replace(
                    signature,
                    signature
                    + """
                    eprintln!("FRONTIER {} {} {}", self.layers.len(),
                        self.layers.iter().map(|x| x.outputs).max().unwrap().ilog2(),
                        self.layers.iter().map(|x| x.outputs).sum::<usize>());
                """,
                )
            for cap in (4, 8):
                variant, hits = re.subn(
                    r"(?m)^const FRONTIER_SCRATCH_BYTES: usize = [48] << 20;$",
                    f"const FRONTIER_SCRATCH_BYTES: usize = {cap} << 20;",
                    code,
                )
                assert hits == 1, path
                path.write_text(variant)
                build(core, out)
                shutil.copy2(out / "worker", out / f"{mode}{cap}")


def inputs(seed, family, order):
    if seed:
        return fixture(family, couplings(seed)[:16], order)
    kind = "grid14" if family == "grid" else "complement-grid14"
    return wider(228, kind, 196, order, reference=False)[:2]


def expected(seed, family):
    gates, addresses = inputs(seed, family, "logical")
    if seed:
        values = reference(logical_rows(family, couplings(seed)[:16]), addresses)
    else:
        phases = [0] * 228
        for line in gates:
            if line.startswith("T "):
                phases[int(line[2:])] += 1
        values = {
            a: grid_reference(14, 14, phases, a, family == "complement")
            for a in dict.fromkeys(addresses)
        }
    return [values[a] for a in addresses]


def run(workers, output, repeats, seeds=(0, *SEEDS)):
    if repeats < 1:
        raise ValueError("repeats must be positive")
    rows, outputs, statuses = [], {}, {}
    with tempfile.TemporaryDirectory() as folder:
        gates_file, query_file, dest = [Path(folder) / s for s in ("g", "q", "out")]
        fixture_id = 0
        arms = tuple(workers)
        for seed in seeds:
            n = 160 if seed else 228
            for family in ("grid", "complement"):
                for order in ("logical", "shuffled"):
                    gates, addresses = inputs(seed, family, order)
                    gates_file.write_text("\n".join(gates))
                    query_file.write_text("\n".join(map(str, addresses)))
                    for trial in range(repeats):
                        first = (fixture_id + trial) % len(arms)
                        sequence = arms[first:] + arms[:first]
                        for i, arm in enumerate(sequence):
                            status, route, ms, wall, rss, raw = run_one(
                                workers[arm], n, gates_file, query_file, dest
                            )
                            assert status in ("ok", "RSS guard", "heap guard"), (
                                seed,
                                family,
                                order,
                                arm,
                                status,
                            )
                            key = (seed, family, order, arm)
                            assert statuses.setdefault(key, (status, route)) == (
                                status,
                                route,
                            )
                            digest = ""
                            if raw is not None:
                                assert route == "CutRankTree" and len(raw) == 16 * len(
                                    addresses
                                )
                                assert raw == outputs.setdefault((seed, family), raw), (
                                    key
                                )
                                digest = sha256(raw).hexdigest()
                            rows.append(
                                dict(
                                    core="6x10+16" if seed else "14x14",
                                    qubits=n,
                                    seed=seed or "",
                                    family=family,
                                    order=order,
                                    gates=len(gates),
                                    arm=arm,
                                    trial=trial + 1,
                                    position=i + 1,
                                    status=status,
                                    route=route,
                                    public_ms=ms,
                                    wall_ms=round(wall, 4),
                                    peak_MiB=round(rss, 4),
                                    max_relative_error="",
                                    digest=digest,
                                )
                            )
                    fixture_id += 1
                    print(
                        seed,
                        family,
                        order,
                        {a: statuses[seed, family, order, a][0] for a in arms},
                        flush=True,
                    )
    for (seed, family), raw in outputs.items():
        values = [complex(*p) for p in struct.iter_unpack("<dd", raw)]
        refs = expected(seed, family)
        assert len(values) == len(refs) == 6 and values[1] == values[-1]
        errors = []
        for val, ref in zip(values, refs):
            if ref:
                errors.append(abs(val - ref) / abs(ref))
            else:
                assert val == 0
        worst = max(errors, default=0)
        assert worst < 1e-12, (seed, family, worst)
        for row in rows:
            if (
                row["seed"] == (seed or "")
                and row["family"] == family
                and row["digest"]
            ):
                row["max_relative_error"] = worst
        print("verified", seed, family, worst, flush=True)
    with output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def trace_plans(workers, output):
    rows = []
    with tempfile.TemporaryDirectory() as folder:
        g, q, dest = [Path(folder) / s for s in ("g", "q", "out")]
        for seed in (0, *SEEDS):
            n = 160 if seed else 228
            for family in ("grid", "complement"):
                for order in ("logical", "shuffled"):
                    gates, addresses = inputs(seed, family, order)
                    g.write_text("\n".join(gates))
                    q.write_text("\n".join(map(str, addresses)))
                    for arm in workers:
                        proc = subprocess.run(
                            [workers[arm], str(n), g, q, dest],
                            env={**os.environ, **THREADS},
                            capture_output=True,
                            text=True,
                            timeout=5,
                        )
                        assert proc.returncode in (0, 86, 87), proc.stderr
                        selected = set(
                            line
                            for line in proc.stderr.splitlines()
                            if line.startswith("FRONTIER ")
                        )
                        assert len(selected) == int(proc.returncode == 0), (
                            arm,
                            selected,
                        )
                        width, live, states = (
                            next(iter(selected)).split()[1:]
                            if selected
                            else ("", "", "")
                        )
                        rows.append(
                            dict(
                                core="6x10+16" if seed else "14x14",
                                seed=seed or "",
                                family=family,
                                order=order,
                                arm=arm,
                                exit_code=proc.returncode,
                                region_wires=width,
                                max_live_wires=live,
                                boundary_assignments=states,
                                digest=sha256(dest.read_bytes()).hexdigest()
                                if selected
                                else "",
                            )
                        )
    with output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    b = sub.add_parser("build")
    b.add_argument("greedy_core", type=Path)
    b.add_argument("ordered_core", type=Path)
    b.add_argument("out", type=Path)
    b.add_argument(
        "--near-core", type=Path, help="also build the narrower near-tie traversal"
    )
    b.add_argument(
        "--trace", action="store_true", help="build separate frontier diagnostics"
    )
    d = sub.add_parser("trace")
    d.add_argument("worker_dir", type=Path)
    d.add_argument("output", type=Path)
    r = sub.add_parser("run")
    r.add_argument("worker_dir", type=Path)
    r.add_argument("output", type=Path)
    r.add_argument("--repeats", type=int, default=5)
    r.add_argument(
        "--seeds", type=int, nargs="+", choices=(0, *SEEDS), default=(0, *SEEDS)
    )
    for cmd in (r, d):
        cmd.add_argument("--arms", nargs="+", choices=(*ARMS, *NEAR_ARMS), default=ARMS)
    args = p.parse_args()
    if args.command == "build":
        sources = [("greedy", args.greedy_core), ("order", args.ordered_core)]
        if args.near_core:
            sources.append(("near", args.near_core))
        build_workers(sources, args.out.resolve(), args.trace)
    else:
        workers = {a: args.worker_dir.resolve() / a for a in args.arms}
        if args.command == "trace":
            trace_plans(workers, args.output)
        else:
            run(workers, args.output, args.repeats, args.seeds)
