"""Validate separate-process orbital sweep outputs and collect the tables."""

import csv
from pathlib import Path
import sys
from manganese_report import EV

RAW = "basis k state mode basis_size projection_trace ci_hartree correction_hartree spin_squared seconds rss_MiB sector preparation_l2 energy_roundtrip_hartree residual_hartree".split()
SEARCH = "basis k state sector quantsim_hartree reference_hartree error_hartree spin_squared penalized_residual_hartree padding iterations optimizer_success seconds".split()
GAPS = "k mode B1_eV B2_eV spacing_eV max_sector max_rss_MiB sum_worker_seconds".split()
STATES = ("anion", "B1", "B2")


def load(path, fields, k, state):
    with path.open() as f:
        [row] = list(csv.reader(f))
    r = dict(zip(fields, row, strict=True))
    assert (r["basis"], int(r["k"]), r["state"]) == ("def2-tzvpd", k, state)
    return r


def write(name, fields, rows):
    with open(name + ".csv", "w") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(folder, largest):
    with open("manganese_capacity.csv") as f:
        dims = {
            (int(r["orbitals"]), r["state"]): int(r["determinants"])
            for r in csv.DictReader(f)
        }
    raw, search, gaps = [], [], []
    previous = {}
    for k in [*range(10, largest + 1), 23]:
        for mode in ("ci", "pt") if k <= 12 else ("ci",):
            rows = []
            es = []
            for state in STATES:
                r = load(folder / f"{k}.{state}.{mode}.res", RAW, k, state)
                assert int(r["sector"]) == dims[k, state] and r["mode"] == mode
                e = float(r["ci_hartree"])
                if k != 23 and mode == "ci":
                    assert e <= previous.get(state, 0) + 1e-8
                    previous[state] = e
                if mode == "pt":
                    assert abs(e - previous[state]) < 1e-8
                    e += float(r["correction_hartree"])
                es.append(e)
                rows.append(r)
            raw.extend(rows)
            a, b = [EV * (e - es[0]) for e in es[1:]]
            gaps.append(
                dict(
                    zip(
                        GAPS,
                        [
                            k,
                            mode,
                            a,
                            b,
                            b - a,
                            max(int(r["sector"]) for r in rows),
                            max(float(r["rss_MiB"]) for r in rows),
                            sum(float(r["seconds"]) for r in rows),
                        ],
                        strict=True,
                    )
                )
            )
        if k <= 12:
            for state in STATES:
                r = load(folder / f"{k}.{state}.search", SEARCH, k, state)
                assert int(r["sector"]) == dims[k, state]
                assert abs(float(r["reference_hartree"]) - previous[state]) < 1e-8
                assert r["optimizer_success"] == "1"
                assert abs(float(r["error_hartree"])) < 1e-8
                assert (
                    abs(float(r["spin_squared"]) - (6 if state == "anion" else 3.75))
                    < 1e-7
                )
                search.append(r)
    write("manganese_extent", RAW, raw)
    write("manganese_extent_gaps", GAPS, gaps)
    write("manganese_extent_search", SEARCH, search)


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]))
