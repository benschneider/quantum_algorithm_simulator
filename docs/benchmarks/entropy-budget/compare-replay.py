"""Check the 5 GB replay and plot whole-process memory on matched families."""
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
    cases = {}
    with (HERE / name).open() as f:
        for row in csv.DictReader(f):
            if int(row["budget_bytes"]) != CAP:
                continue
            key = (row["family"], int(row["edge_slots"]), int(row["entropy_bits"]), int(row["trial"]))
            assert key not in cases
            assert row["status"] in ("fits", "heap_guard", "rss_guard")
            if row["status"] == "fits":
                assert int(row["peak_rss_bytes"]) <= CAP
                assert float(row["amplitude_relative_error"]) < 1e-10
            cases[key] = row
    return cases


baseline = read("trials.csv")
replay = read("replay-5gb.csv")
assert len(replay) == 738 and baseline.keys() == replay.keys()
for key, row in replay.items():
    for col in ["status", "route", "gates", "state_bytes", "amplitude_relative_error"]:
        assert row[col] == baseline[key][col], (key, col)

wide = read("wide-stars-5gb.csv")
assert len(wide) == 36 and not replay.keys() & wide.keys()
production = replay | wide
qdd = read("qdd-5gb.csv")
assert len(qdd) == 412
assert qdd.keys() == {k for k in production if k[0] in ("star", "chain")}
for key, row in qdd.items():
    assert row["status"] == "fits"
    if production[key]["status"] == "fits":
        assert row["gates"] == production[key]["gates"]

fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True, layout="constrained")
for ax, family in zip(axes, ["star", "chain"]):
    for label, cases, color, marker in [
        ("Production auto", production, "#943b56", "o"),
        ("Experimental QDD", qdd, "#006d77", "s"),
    ]:
        peaks = defaultdict(list)
        stopped = set()
        for (name, _, bits, _), row in cases.items():
            if name != family or bits == 0:
                continue
            if row["status"] == "fits":
                peaks[bits].append(int(row["peak_rss_bytes"]) / 1e6)
            else:
                stopped.add(bits)
        x = sorted(peaks)
        ax.plot(x, [median(peaks[k]) for k in x], marker=marker, markersize=3, lw=1.5,
                label=label, color=color)
        if stopped:
            ax.scatter(sorted(stopped), [CAP / 1e6] * len(stopped), marker="x", color=color,
                       label="Allocation refused", zorder=3)
    ax.axhline(CAP / 1e6, color="#6e6e6e", lw=.8, ls="--")
    ax.set(title=f"Signed-phase {family}", xlabel="Generator entropy (bits)", yscale="log",
           xlim=(96, 203), ylim=(1, 8500), xticks=[100, 125, 150, 175, 199])
    ax.grid(axis="y", alpha=.22)
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("Median peak process memory (decimal MB)")
axes[0].set_yticks([2, 10, 100, 1000, 5000], labels=["2", "10", "100", "1,000", "5,000"])
axes[0].legend(frameon=False, fontsize=8, loc="center right")
fig.suptitle("100 qubits under a 5 GB memory budget", fontweight="bold")
fig.savefig(HERE / "replay-5gb.png", dpi=160)
