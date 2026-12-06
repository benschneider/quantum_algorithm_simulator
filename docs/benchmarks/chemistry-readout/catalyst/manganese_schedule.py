"""Vary the schedule of independent gates while preserving every per-wire order."""

import csv
from pathlib import Path
import sys
import time
import numpy as np
from manganese_auto import Auto, old, encode


def schedules(gates):
    # Preserve every pair of overlapping gates, including commuting pairs.
    wires = [
        (1 << int(x)) | (1 << int(z)) if slot == 2**64 - 1 else int(x | z)
        for x, z, slot in gates
    ]
    deps = [{j for j in range(i) if wires[j] & w} for i, w in enumerate(wires)]
    yield "original", gates
    for seed in range(33):
        rng = np.random.default_rng(seed)
        order = []
        todo = set(range(len(gates)))
        while todo:
            options = [i for i in sorted(todo) if not deps[i] & todo]
            j = (
                min(options, key=lambda i: (gates[i, 2] != 2**64 - 1, i))
                if seed == 0
                else rng.choice(options)
            )
            todo.remove(j)
            order.append(j)
        yield "eager" if seed == 0 else f"seed{seed}", gates[order]


def check(folder):
    k = 23
    a = Auto(folder, k, "auto")
    n, gates, addr, mix = encode(old.DIMS[k])
    m = np.load(folder / "23.npy")
    params = old.frames(k)
    # Direct baseline independent of the schedule planner.
    direct = old.Plan(folder, k, "direct")
    ref = [direct.direct(x) for x in params]
    direct.close()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "schedule",
            "accepted",
            "groups",
            "local_responses",
            "coefficients",
            "setup_ms",
            "max_energy_Eh",
            "max_gradient_Eh_rad",
            "max_schedule_deviation",
        ]
    )
    seen = set()
    canonical = [np.r_[v, f] for v, f in map(a.direct, params)]
    for name, g in schedules(gates):
        assert g.tobytes() not in seen
        seen.add(g.tobytes())
        info = np.zeros(n + 2, dtype="u8")
        start = time.perf_counter()
        h = a.dll.weighted_new(n, len(mix), len(g), g, len(addr), addr, m, info)
        elapsed = 1e3 * (time.perf_counter() - start)
        if not h:
            assert "--baseline" in sys.argv, name
            out.writerow([name, 0, "", "", "", elapsed, "", "", ""])
            continue
        assert np.array_equal(info, a.info)
        drift = 0
        worst = np.zeros(2)
        old_handle = a.handle
        a.handle = h
        try:
            for x, (e, d), expected in zip(params, ref, canonical, strict=True):
                v, f = a.direct(x)
                drift = max(drift, np.max(abs(np.r_[v, f] - expected)))
                assert drift < 1e-10
                err = [abs(v - e), np.max(abs(f - d))]
                assert np.max(err) < 1e-9
                worst = np.maximum(worst, err)
        finally:
            a.close()
            a.handle = old_handle
        out.writerow(
            [
                name,
                1,
                "+".join(str(int(x).bit_count()) for x in info[2:] if x),
                info[1],
                info[0],
                elapsed,
                *worst,
                drift,
            ]
        )
    a.close()


if __name__ == "__main__":
    check(Path(sys.argv[1]))
