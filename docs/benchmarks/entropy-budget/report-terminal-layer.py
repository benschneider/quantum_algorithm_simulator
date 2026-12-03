"""Check terminal-layer coverage and correctness, and plot the star memory curves."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
CAP = 5_000_000_000


def read(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f))


old = [r for name in ("phase-entropy-replay.csv", "phase-entropy-wide.csv",
                      "phase-entropy-boundary.csv") for r in read(name)]
new = read("terminal-layer-trials.csv")
assert len(old) == 1004
assert len(new) == 2229  # 942 controls plus 99 * (12 masks + 1 fixed-sign star)


def key(row):
    return (row["family"], int(row["edge_slots"]), int(row["entropy_bits"]), int(row["trial"]))


cases = {key(r): r for r in new}
assert len(new) == len(cases)
for r in old:
    updated = cases[key(r)]
    assert updated["sweep"] == r["sweep"]
    if r["status"] == "fits":
        assert r["route"] == updated["route"] and r["gates"] == updated["gates"]
        if r["family"] != "star-hh":
            assert updated["amplitude_relative_error"] == r["amplitude_relative_error"]
assert all(int(r["budget_bytes"]) == CAP and r["status"] == "fits"
           and int(r["peak_rss_bytes"]) <= CAP and float(r["amplitude_relative_error"]) < 1e-5
           for r in new)
for e in range(1, 100):
    assert all(("star-hh", e, e + 100, t) in cases for t in range(12))
    assert ("star-hh", e, 0, 0) in cases


def star_peaks(rows, *, fixed=False):
    by_edge = defaultdict(list)
    for r in rows:
        if (r["family"] == "star-hh" and (r["entropy_bits"] == "0") == fixed
                and r["status"] == "fits"):
            by_edge[int(r["edge_slots"])].append(int(r["peak_rss_bytes"]) / 1e6)
    return {e: median(v) for e, v in sorted(by_edge.items())}


old_peaks, new_peaks = star_peaks(old), star_peaks(new)
fixed = star_peaks(new, fixed=True)
fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.3), layout="constrained")
left.plot(old_peaks.keys(), old_peaks.values(), "o-", color="#93354f", label="Previous")
narrow = [e for e in new_peaks if 22 <= e <= 27]
left.plot(narrow, [new_peaks[e] for e in narrow], "o-", color="#066766", label="Terminal layer")
left.axhline(CAP / 1e6, color="#666", ls="--", lw=.8)
left.scatter([27], [CAP / 1e6], color="#93354f", marker="x", s=70, zorder=4,
             label="Previous allocation refused")
left.set(title="Previous memory boundary", xticks=range(22, 28),
         ylabel="Peak process memory (MB, log scale)", yscale="log", ylim=(1.5, 8500))
left.set_yticks([2, 10, 100, 1000, 5000], labels=["2", "10", "100", "1,000", "5,000"])
right.plot(new_peaks.keys(), new_peaks.values(), color="#066766", label="Random signs, median of 12")
right.plot(fixed.keys(), fixed.values(), ls="--", color="#a55b13", label="Fixed signs")
right.set(title="Terminal layer across the star", ylabel="Peak process memory (MB)",
          xlim=(1, 99), ylim=(0, max(*new_peaks.values(), *fixed.values()) * 1.2), xticks=[1, 25, 50, 75, 99])
for ax in (left, right):
    ax.set_xlabel("Star edges")
    ax.grid(axis="y", alpha=.2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8)
fig.suptitle("100-qubit signed stars with H on the hub and one leaf", fontweight="bold")
fig.savefig(HERE / "terminal-layer-memory.png", dpi=160)
