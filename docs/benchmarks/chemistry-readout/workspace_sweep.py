"""Run all three preparation modes in rotating order with worker CPU accounting."""

import csv
import os
import subprocess
import sys
from pathlib import Path


def specs():
    modes = ["rebuild", "cached", "workspace"]
    counts = [1, 3, 5, 9]
    for i in range(len(modes)):
        for count in counts[::-1] if i % 2 else counts:
            for mode in modes[i:] + modes[:i]:
                yield f"{mode}:{count}"


def check_reference():
    from trial_sweep import HERE  # sets numerical thread limits before importing PySCF
    from energy_accuracy import fci_total

    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "basis",
            "angstrom",
            "verified_trial_Eh",
            "fci_Eh",
            "fci_residual_Eh",
            "abs_error_Eh",
        ]
    )
    with (HERE / "trial-reference.csv").open() as file:
        for row in csv.DictReader(file):
            energy, residual = fci_total(row["angstrom"], row["basis"])
            diff = abs(float(row["energy_Eh"]) - energy)
            assert residual < 1e-10 and diff < 1e-9
            out.writerow(
                [
                    row["basis"],
                    row["angstrom"],
                    row["energy_Eh"],
                    energy,
                    residual,
                    diff,
                ]
            )


def summarize(path, *, loads=False):
    """Render the matched sweep table, checking that every worker got work."""
    from collections import defaultdict
    from statistics import median

    groups = defaultdict(list)
    bases = {"cc-pvtz": (28, 67), "cc-pvqz": (60, 74)}
    modes = ("rebuild", "cached", "workspace")
    counts = (1, 3, 5, 9)
    with path.open() as file:
        for row in csv.DictReader(file):
            orbitals, trials = bases[row["basis"]]
            n = int(row["workers"])
            key = orbitals, n, row["mode"]
            assigned = list(map(int, row["trials_per_worker"].split("/")))
            if len(assigned) != n or min(assigned) <= 0 or sum(assigned) != trials:
                raise ValueError(f"unexpected assignments for {key}: {assigned}")
            totals = {}
            for field in ("python_cpu_s", "native_cpu_s", "assigned_s"):
                times = list(map(float, row[field + "_per_worker"].split("/")))
                if len(times) != n:
                    raise ValueError(f"missing worker times for {key}")
                totals[field] = sum(times)
            ready = float(row["ready_s"])
            row["cores"] = (totals["python_cpu_s"] + totals["native_cpu_s"]) / ready
            row["python_cores"] = totals["python_cpu_s"] / ready
            row["rust_cores"] = totals["native_cpu_s"] / ready
            row["min_trials"], row["max_trials"] = min(assigned), max(assigned)
            row["assigned"] = 100 * totals["assigned_s"] / (n * ready)
            row["generation_ms"] = 1000 * float(row["encode_s"])
            groups[key].append(row)
    expected = {(w, n, m) for w, _ in bases.values() for n in counts for m in modes}
    if expected != set(groups) or any(len(r) != 3 for r in groups.values()):
        raise ValueError("expected three complete repetitions of the matched sweep")
    if loads:
        print("| Orbitals | Workers | Trials per worker | Python process cores | Rust process cores | Time assigned |")
        print("|---:|---:|---:|---:|---:|---:|")
        for w, _ in bases.values():
            for n in counts:
                rows = groups[w, n, "workspace"]
                lo = min(r["min_trials"] for r in rows)
                hi = max(r["max_trials"] for r in rows)
                trials = str(lo) if lo == hi else f"{lo}–{hi}"
                py, rust, assigned = (
                    median(r[k] for r in rows)
                    for k in ("python_cores", "rust_cores", "assigned")
                )
                print(f"| {w} | {n} | {trials} | {py:.2f} | {rust:.2f} | {assigned:.1f}% |")
        return
    print(
        "| Orbitals | Workers | Generation (ms) | Ready (s) | Full (s) | Peak (MiB) | Cores used¹ | Assigned¹ |"
    )
    print("|---:|---:|---:|---:|---:|---:|---:|---:|")
    for w, _ in bases.values():
        for n in counts:
            cells = [str(w), str(n)]
            for field, digits, aggregate in (
                ("generation_ms", 2, median),
                ("ready_s", 3, median),
                ("launch_to_result_s", 3, median),
                ("peak_MiB", 0, max),
            ):
                cells.append(
                    " / ".join(
                        format(
                            aggregate(float(r[field]) for r in groups[w, n, m]),
                            f".{digits}f",
                        )
                        for m in modes
                    )
                )
            current = groups[w, n, "workspace"]
            cells.append(f"{median(r['cores'] for r in current):.2f}")
            cells.append(f"{median(r['assigned'] for r in current):.1f}%")
            print("| " + " | ".join(cells) + " |")


if __name__ == "__main__":
    if sys.argv[1:2] in (["--summary"], ["--loads"]):
        summarize(Path(sys.argv[2]), loads=sys.argv[1] == "--loads")
        sys.exit()
    if sys.argv[1:] == ["--fci"]:
        check_reference()
        sys.exit()
    subprocess.run(
        [
            sys.executable,
            Path(__file__).with_name("trial_sweep.py"),
            sys.argv[1],
            *specs(),
        ],
        env={
            **os.environ,
            "H2_LOAD": "1",
            "H2_INTEGRALS": "bounded",
            "H2_PROFILE": "1",
        },
        check=True,
    )
