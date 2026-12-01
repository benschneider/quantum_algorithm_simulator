"""Run from any directory on macOS/Linux. Reference checks require NumPy and Qulacs."""

import csv
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WORK = ROOT / "target/dense-crossover"
WORK.mkdir(parents=True, exist_ok=True)
WIDTHS = (20, 21, 22, 24)
DEPTHS = (1, 2, 4, 8)
ROUTES = ("auto", "dense", "grouped")
SEED = 53


def fixture(n):
    rng = random.Random(SEED + n)
    rows = []
    for r in range(max(DEPTHS)):
        for q in range(n):
            angle = rng.uniform(0.65, 2.45) * rng.choice((-1, 1))
            rows.append(f"{2 * r} {rng.choice(('RX', 'RY'))} {q} {angle:.9g}")
        wires = list(range(n))
        while True:
            rng.shuffle(wires)
            pairs = list(zip(wires[::2], wires[1::2]))
            if all(abs(a - b) >= n // 4 for a, b in pairs):
                break
        rows.extend(f"{2 * r + 1} CX {a} {b}" for a, b in pairs)
    (WORK / f"{n}.ops").write_text("\n".join(rows) + "\n")
    probes = [0, (1 << n) - 1] + random.Random(731 + n).sample(
        range(1, (1 << n) - 1), 254
    )
    (WORK / f"{n}.idx").write_text("\n".join(map(str, probes)))


def build():
    core = WORK / "core"
    shutil.copytree(
        ROOT / "crates/quantsim_core",
        core,
        dirs_exist_ok=True,
        ignore=shutil.ignore_patterns("target", ".git", "LICENSE*"),
    )
    source = core / "src/core/circuit.rs"
    s = source.read_text()
    line = "let final_probabilities = state.probabilities();"
    assert s.count(line) == 1
    source.write_text(
        s.replace(
            line,
            "let prob_start = std::time::Instant::now();\n        "
            + line
            + '\n        eprintln!("prob_ns={}", prob_start.elapsed().as_nanos());',
        )
    )
    src = WORK / "src"
    src.mkdir(exist_ok=True)
    shutil.copyfile(HERE / "worker.rs", src / "main.rs")
    (WORK / "Cargo.toml").write_text(
        '[workspace]\n[package]\nname="dense-crossover"\nversion="0.1.0"\nedition="2021"\n[dependencies]\nquantsim_core={path="core",features=["quadratic-stabilizer-index"]}\nnalgebra="0.34"\n'
    )
    shutil.copyfile(ROOT / "crates/quantsim_core/Cargo.lock", WORK / "Cargo.lock")
    subprocess.run(
        [
            "cargo",
            "build",
            "--offline",
            "--release",
            "--manifest-path",
            str(WORK / "Cargo.toml"),
            "--target-dir",
            str(WORK / "build"),
        ],
        check=True,
    )


def args(n, d, route):
    return [
        str(WORK / "build/release/dense-crossover"),
        str(n),
        str(d),
        route,
        str(WORK / f"{n}.ops"),
        str(WORK / f"{n}.idx"),
    ]


def sweep():
    fields = "width rounds gates trial route backend largest_final_group evolution_ms readout_ms total_ms peak_mib".split()
    with (HERE / "trials.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(fields)
        for trial in range(3):
            for n in WIDTHS:
                for d in DEPTHS:
                    offset = (trial + DEPTHS.index(d)) % len(ROUTES)
                    for route in ROUTES[offset:] + ROUTES[:offset]:
                        label = f"{n}-{d}-{route}"
                        with (
                            (WORK / "stdout").open("w") as out,
                            (WORK / "stderr").open("w") as err,
                        ):
                            actions = [
                                (os.POSIX_SPAWN_DUP2, out.fileno(), 1),
                                (os.POSIX_SPAWN_DUP2, err.fileno(), 2),
                            ]
                            cmd = args(n, d, route)
                            pid = os.posix_spawn(
                                cmd[0], cmd, os.environ, file_actions=actions
                            )
                            _, status, usage = os.wait4(pid, 0)
                        if status:
                            raise RuntimeError((label, (WORK / "stderr").read_text()))
                        header, values = (WORK / "stdout").read_text().splitlines()
                        backend, size, run, query = header.split(",")
                        prob = re.search(
                            r"prob_ns=(\d+)", (WORK / "stderr").read_text()
                        )
                        assert bool(prob) == (backend == "dense")
                        p = int(prob[1]) if prob else 0
                        size = int(size) or ""
                        rss = usage.ru_maxrss / (
                            2**20 if sys.platform == "darwin" else 1024
                        )
                        w.writerow(
                            [
                                n,
                                d,
                                d * (n + n // 2),
                                trial + 1,
                                route,
                                backend,
                                size,
                                (int(run) - p) / 1e6,
                                (int(query) + p) / 1e6,
                                (int(run) + int(query)) / 1e6,
                                rss,
                            ]
                        )
                        f.flush()
                        vpath = WORK / (label + ".values")
                        if trial:
                            assert vpath.read_text() == values
                        else:
                            vpath.write_text(values)


if __name__ == "__main__":
    dispatch = (ROOT / "crates/quantsim_ui/src/state/circuit_state.rs").read_text()
    assert "MAX_DENSE_QUBITS: usize = 21;" in dispatch, (
        "Update the editor dispatch mirror"
    )
    os.environ["RAYON_NUM_THREADS"] = "1"
    for width in WIDTHS:
        fixture(width)
    build()
    sweep()
