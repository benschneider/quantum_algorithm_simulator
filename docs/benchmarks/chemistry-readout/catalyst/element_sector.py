"""Compare old paired and local sector evaluators on matched molecular trials."""

import ctypes
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
import element_series as e


def run(folder, key, n, mode, mixed):
    if mode == "paired":
        e.old.lib = lambda _: ctypes.CDLL(str(folder / "paired-worker"))
    try:
        e.worker(folder, key, n, mixed)
    except ValueError as ex:
        if str(ex) != "plan declined" or mode != "paired" or not mixed:
            raise
        print("null")


def bench(folder):
    times, summary = [], []
    for key in e.MODELS:
        apply = e.operator(folder, key)
        for mixed in [False, True] if key != "Be" else [False]:
            for n in [4, 112] if mixed else [1, 112]:
                y, _ = e.reference(key, n, apply, mixed)
                modes = ["sector"]
                if (folder / "paired-worker").exists():
                    modes += ["paired"]
                runs = {m: [] for m in modes}
                for rep in range(5):
                    for m in modes[:: (-1) ** rep]:
                        if m == "paired" and mixed and rep:
                            continue
                        out = json.loads(
                            subprocess.check_output(
                                [
                                    sys.executable,
                                    __file__,
                                    str(folder),
                                    key,
                                    str(n),
                                    m,
                                    str(int(mixed)),
                                ]
                            )
                        )
                        if mixed and m == "paired":
                            assert out is None
                            continue
                        r, v = out
                        assert y.shape == np.shape(v)
                        err = abs(y - v)
                        assert err.max() < 1e-10
                        r.update(
                            mode=m,
                            pattern="mixed" if mixed else "paired",
                            energies=len(y),
                            gradients=y[:, 1:].size,
                            max_energy_Eh=err[:, 0].max(),
                            max_gradient_Eh_rad=err[:, 1:].max(),
                        )
                        runs[m].append(r)
                        times.append(dict(rep=rep, **r))
                for m, rs in runs.items():
                    if not rs:
                        continue
                    r = dict(rs[0])
                    for k in ["setup_ms", "warm_us", "rss_MiB"]:
                        r[k] = np.median([v[k] for v in rs])
                    for k in ["max_energy_Eh", "max_gradient_Eh_rad"]:
                        r[k] = max(v[k] for v in rs)
                    summary.append(r)
    e.old.save(e.old.HERE / "element_sector_times.csv", times)
    e.old.save(e.old.HERE / "element_sector.csv", summary)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    if len(sys.argv) == 2:
        bench(folder)
    else:
        run(folder, sys.argv[2], int(sys.argv[3]), sys.argv[4], bool(int(sys.argv[5])))
