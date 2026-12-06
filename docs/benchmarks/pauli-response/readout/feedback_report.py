"""Validate fixed budgets, then bootstrap paired mean gains by whole trial."""

import csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).parent / "feedback"
ARMS = ("before", "after", "sham")


def report(suffix):
    with open(HERE / ("trials" + suffix + ".csv")) as file:
        rows = list(csv.DictReader(file))
    assert [int(r["trial"]) for r in rows] == list(range(384))
    assert all(
        r["calibration_shots"] == "4096" and r["evaluation_shots"] == "16384"
        for r in rows
    )
    summary = []
    rng = np.random.default_rng(47902)
    for group, count in [("nominal", 256), ("weak", 64), ("zero", 64)]:
        sub = [r for r in rows if r["cohort"] == group]
        assert len(sub) == count

        def col(key):
            x = np.array([float(r[key]) for r in sub])
            assert np.isfinite(x).all()
            return x

        initial = np.stack([col(f"offset{i}") for i in range(8)], axis=1)
        delta = np.stack([col(f"correction{i}") for i in range(8)], axis=1)
        lo, hi = {"nominal": (0.03, 0.09), "weak": (0.003, 0.009), "zero": (0, 0)}[
            group
        ]
        assert np.all((abs(initial) >= lo) & (abs(initial) <= hi))
        assert np.all(delta * 2048 == np.rint(delta * 2048))
        if group != "zero":
            assert np.unique(np.sign(initial), axis=0).shape[0] == count
        r = dict(
            cohort=group,
            trials=count,
            initial_rms=float(np.mean(initial**2) ** 0.5),
            residual_rms=float(np.mean((initial + delta) ** 2) ** 0.5),
        )
        draws = rng.integers(count, size=(10000, count))

        def diff(key, x):
            boot = x[draws].mean(axis=1)
            r[key] = x.mean()
            r[key + "_lo"], r[key + "_hi"] = np.quantile(boot, [0.025, 0.975])

        p = {}
        for arm in ARMS:
            for metric in ["returns", "clean_returns", "ideal", "noisy"]:
                x = col(arm + "_" + metric)
                if "returns" in metric:
                    assert np.all(x == np.rint(x))
                    x = x / 16384
                assert np.all((x >= 0) & (x <= 1))
                p[arm, metric] = x
                r[arm + "_" + metric] = x.mean()
            # Aggregated sampled return counts should agree with exact distribution.
            for sampled, expected in [("returns", "noisy"), ("clean_returns", "ideal")]:
                x, y = p[arm, sampled], p[arm, expected]
                assert (
                    abs((x - y).sum())
                    <= 6 * np.sqrt(np.sum(y * (1 - y)) / 16384) + 1e-12
                )
        for metric in ("ideal", "noisy"):
            assert np.array_equal(p["before", metric], p["sham", metric])
        for name, a, b in [
            ("gain", "after", "before"),
            ("sham_gain", "sham", "before"),
            ("vs_sham", "after", "sham"),
        ]:
            diff(name, 100 * (p[a, "returns"] - p[b, "returns"]))
        diff(
            "clean_gain",
            100 * (p["after", "clean_returns"] - p["before", "clean_returns"]),
        )
        r["fresh_wins"] = int(np.sum(p["after", "returns"] > p["before", "returns"]))
        r["ideal_wins"] = int(np.sum(p["after", "ideal"] > p["before", "ideal"]))
        r["max_ref_error"] = max(col(arm + "_ref_error").max() for arm in ARMS)
        assert r["max_ref_error"] < 1e-12
        summary.append(r)
        print(group, {k: round(float(v), 6) for k, v in r.items() if k != "cohort"})
    with open(HERE / ("summary" + suffix + ".csv"), "w") as f:
        w = csv.DictWriter(f, fieldnames=summary[0], lineterminator="\n")
        w.writeheader()
        w.writerows(summary)


if __name__ == "__main__":
    report("")
    report("_repeat")
