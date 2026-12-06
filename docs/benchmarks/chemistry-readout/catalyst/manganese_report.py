"""Compare both electronic detachment channels with Table V, in eV."""

from pathlib import Path
import csv
import itertools
import sys

EV = 27.211386245988
OBS = (2.26, 3.09)
BASIS = ("def2-svpd", "def2-tzvpd")


def summarize(path):
    with open(path) as f:
        data = list(csv.DictReader(f))
    bykey = {(r["basis"], int(r["size"]), r["state"], r["frame"]): r for r in data}
    assert len(bykey) == len(data) == 30
    for r in data:
        assert abs(float(r["spin_squared"]) - float(r["target_spin_squared"])) < 1e-10
        assert float(r["error_hartree"]) >= -1e-10
        assert float(r["residual_hartree"]) >= 0
    for k in ["error_hartree", "residual_hartree", "padding"]:
        worst = max(data, key=lambda r: abs(float(r[k])))
        print(
            k,
            worst[k],
            worst["basis"],
            worst["size"],
            worst["state"],
            worst["frame"],
            file=sys.stderr,
        )
    for basis, frame, name in itertools.product(
        BASIS, ("relaxed", "common"), ("anion", "B1", "B2")
    ):
        if name == "anion" and frame == "common":
            continue
        exact = [
            float(bykey[basis, n, name, frame]["full_ci_hartree"]) for n in (6, 8, 9)
        ]
        assert all(b <= a + 1e-9 for a, b in zip(exact, exact[1:]))
    result = []
    for basis in BASIS:
        for n, frame in [(6, "DFT")] + list(
            itertools.product([6, 8, 9], ["relaxed", "common"])
        ):
            start = bykey[basis, n, "anion", "relaxed"]
            final = [
                bykey[basis, n, s, "relaxed" if frame == "DFT" else frame]
                for s in ("B1", "B2")
            ]

            def values(key):
                return [EV * (float(r[key]) - float(start[key])) for r in final]

            a, b = values("scf_hartree" if frame == "DFT" else "quantsim_hartree")
            e, f = values("full_ci_hartree")
            result.append(
                dict(
                    basis=basis,
                    orbitals="" if frame == "DFT" else n,
                    frame=frame,
                    B1_eV=a,
                    B2_eV=b,
                    spacing_eV=b - a,
                    B1_error_eV=a - OBS[0],
                    B2_error_eV=b - OBS[1],
                    max_solver_error_eV=""
                    if frame == "DFT"
                    else max(abs(a - e), abs(b - f)),
                )
            )
            print(
                basis, n, frame, *(round(v, 3) for v in (a, b, b - a)), file=sys.stderr
            )
    w = csv.DictWriter(sys.stdout, fieldnames=result[0], lineterminator="\n")
    w.writeheader()
    w.writerows(result)


if __name__ == "__main__":
    summarize(Path(__file__).with_name("manganese_states.csv"))
