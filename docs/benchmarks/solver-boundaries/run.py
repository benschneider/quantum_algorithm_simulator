"""Run fresh baseline and candidate processes and compare full ordered shot traces."""

import argparse
import csv
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

SEEDS = (53, 103, 197)
CASES = [
    (family, n, 42)
    for n in (18, 22, 24)
    for family in ("fanout-clifford", "chain-t", "fanout-t", "fanout-h")
]
CASES += [
    ("fanout-echo", 18, 42),
    ("steps", 22, 42),
    ("crossing", 32, 42),
    ("crossing-hidden", 32, 42),
]
CASES += [
    (family, width, seed)
    for width in (8, 16)
    for seed in SEEDS
    for family in ("random-t", "random-h")
]
EDITOR = [
    (family, 24, 42)
    for family in ("fanout-clifford", "chain-t", "fanout-t", "fanout-h")
]
EDITOR += [("steps", 22, 42), ("crossing", 32, 42), ("crossing-hidden", 32, 42)]


EDITOR += [(family, 22, seed) for seed in SEEDS for family in ("random-t", "random-h")]


def one(binary, args):
    # This POSIX data-segment limit and the post-exit RSS check measure different quantities.
    def limit_data():
        _, hard = resource.getrlimit(resource.RLIMIT_DATA)
        limit = 1 << 30 if hard == resource.RLIM_INFINITY else min(hard, 1 << 30)
        resource.setrlimit(resource.RLIMIT_DATA, (limit, hard))

    env = {**os.environ, "RAYON_NUM_THREADS": "1"}
    with subprocess.Popen(
        [binary, *map(str, args)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
        preexec_fn=limit_data if sys.platform.startswith("linux") else None,
    ) as p:
        start = time.monotonic()
        status_note = ""
        while True:
            pid, status, usage = os.wait4(p.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic() - start > 60:
                status_note = "time limit"
            if status_note:
                p.kill()
                _, status, usage = os.wait4(p.pid, 0)
                break
            time.sleep(0.025)
        p.returncode = os.waitstatus_to_exitcode(status)
        out, err = p.stdout.read().strip(), p.stderr.read().strip()
        maxrss = usage.ru_maxrss if sys.platform == "darwin" else usage.ru_maxrss * 1024
        if p.returncode or status_note:
            raise RuntimeError(
                f"{binary.name} {args}: {status_note or p.returncode}\n{err}"
            )
        if maxrss > 1 << 30:
            raise RuntimeError(f"{binary.name} {args}: exceeded 1 GiB peak RSS")
        return out.split(","), maxrss


def save(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bins", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("mode", choices=["verify", "time", "editor"])
    p.add_argument("--trials", type=int, default=5)
    p.add_argument(
        "--suite", choices=["boundaries", "terminal-basis"], default="boundaries"
    )
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    rows = []
    widths = EDITOR if args.mode == "editor" else CASES
    if args.suite == "terminal-basis":
        widths = [
            ("fanout-t", 24, 42),
            ("fanout-h", 24, 42),
            ("steps", 22, 42),
            ("random-h", 22, 53),
            ("random-ry", 22, 53),
            ("random-h-cx", 22, 53),
        ]
        if args.mode == "verify":
            widths += [
                (family, 16, seed)
                for family in ("random-h", "random-ry", "random-h-cx")
                for seed in SEEDS
            ]
    for name, n, seed in widths:
        key = dict(circuit=name, qubits=n, seed=seed)
        if args.mode == "verify":
            shot_lists = []
            for label in ("baseline", "updated"):
                (plan, route, _, error, prefix, shots), _ = one(
                    args.bins / (label + "-core"), (name, n, seed, "verify")
                )
                shot_lists.append(shots.split())
                if label == "baseline":
                    before, before_error = route, error
            left, right = shot_lists
            assert len(left) == len(right)
            step_matches = []
            for step, (old, new) in enumerate(
                zip(before.split(">"), route.split(">"), strict=True)
            ):
                batch = slice(128 * step, 128 * (step + 1))
                step_matches.append(
                    sum(a == b for a, b in zip(left[batch], right[batch]))
                )
                if old == new:
                    assert left[batch] == right[batch], (name, n, seed, old)
            if route == "clifford-diagonal" and prefix:
                assert int(prefix) == len(right)
            rows.append(
                {
                    **key,
                    "before_route": before,
                    "after_route": route,
                    "max_amplitude_error": error,
                    "shot_count": len(left),
                    "same_ordered_shots": sum(a == b for a, b in zip(left, right)),
                    "same_as_clifford_prefix": prefix,
                }
            )
            if args.suite == "terminal-basis":
                rows[-1].update(
                    before_max_amplitude_error=before_error,
                    matching_shots_each_selection=">".join(map(str, step_matches)),
                )
            continue
        modes = (
            ["auto", "direct"]
            if name.startswith("crossing") and args.mode == "time"
            else ["auto"]
        )
        for mode in modes:
            for i in range(args.trials):
                labels = (
                    ("baseline", "updated") if i % 2 == 0 else ("updated", "baseline")
                )
                for label in labels:
                    if args.mode == "editor":
                        (estimate, prior, peak, ms), rss = one(
                            args.bins / (label + "-editor"), (name, n, seed)
                        )
                        row = dict(
                            buffer_estimate_bytes=estimate,
                            heap_before_bytes=prior,
                            heap_peak_bytes=peak,
                            heap_increase_bytes=int(peak) - int(prior),
                            run_ms=ms,
                        )
                    else:
                        (plan, route, ms, error, _, _), rss = one(
                            args.bins / (label + "-core"), (name, n, seed, mode)
                        )
                        row = dict(
                            plan=plan,
                            realized=route,
                            run_ms=ms,
                            max_amplitude_error=error,
                        )
                    rows.append(
                        {
                            **key,
                            "method": mode,
                            "revision": label,
                            "trial": i + 1,
                            **row,
                            "peak_rss_bytes": rss,
                        }
                    )
    save(args.out / (args.mode + ".csv"), rows)


if __name__ == "__main__":
    main()
