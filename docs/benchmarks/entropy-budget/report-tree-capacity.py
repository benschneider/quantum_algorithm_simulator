"""Plot measured RSS and the pass/fail evidence around the tree capacity boundary."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

here = Path(__file__).resolve().parent
with (here / "tree-capacity.csv").open() as source:
    rows = list(csv.DictReader(source))

fig, (memory, boundary) = plt.subplots(1, 2, figsize=(10, 4.1), layout="constrained")
colors = {"natural": "#166d68", "shuffled": "#a14c13"}
for order, color in colors.items():
    fits = defaultdict(list)
    blocked = []
    for row in rows:
        if row["order"] != order:
            continue
        bits = int(row["generator_bits"]) / 1e6
        rss = int(row["peak_rss_bytes"]) / 1e9
        if row["status"] == "fits":
            fits[bits].append(rss)
        else:
            blocked.append((bits, rss))
    xs = sorted(fits)
    memory.plot(xs, [median(fits[x]) for x in xs], color=color, marker="o" if order == "natural" else "s",
                fillstyle="none" if order == "natural" else "full", lw=1.1, ms=4,
                label=order.title())
    if blocked:
        memory.scatter(*zip(*blocked), marker="x", color=color, s=30, zorder=3)
memory.axhline(5, color="#5c6470", ls="--", lw=.9)
memory.set(ylabel="Peak process RSS (decimal GB)", title="Whole-process memory",
           xlabel="Source entropy (million bits)", ylim=(0, 5.35))
handles, labels = memory.get_legend_handles_labels()
handles.append(Line2D([], [], color="#555555", marker="x", ls="none"))
memory.legend(handles, labels + ["Guard stopped trial"], frameon=False, loc="lower right")

# Near the boundary, show every mask separately. Leave untested cells empty.
first_refused = min(int(r["generator_bits"]) for r in rows if r["status"] != "fits")
by_entropy = defaultdict(list)
for row in rows:
    by_entropy[int(row["generator_bits"])].append(row)
failed_endpoints = [bits for bits, rs in by_entropy.items()
                    if len(rs) == 2 * len({r["mask"] for r in rows})
                    and all(r["status"] != "fits" for r in rs)]
last_level = min(failed_endpoints, default=first_refused)
levels = sorted(bits for bits in by_entropy if first_refused * .98 <= bits <= last_level)
masks = sorted({int(r["mask"]) for r in rows})
groups = [(order, m) for order in colors for m in masks]
for row in rows:
    level = int(row["generator_bits"])
    if level not in levels:
        continue
    fits = row["status"] == "fits"
    boundary.scatter(levels.index(level), groups.index((row["order"], int(row["mask"]))),
                     marker="o" if fits else "x", s=60, color="#166d68" if fits else "#a94043",
                     zorder=3)
boundary.set_xticks(range(len(levels)), [f"{v:,}" for v in levels], rotation=20, ha="right")
boundary.set_yticks(range(len(groups)), [f"{order.title()} · {m}" for order, m in groups])
boundary.set(xlim=(-.5,len(levels)-.5), ylim=(len(groups)-.5,-.5),
             title="Boundary trials by wire order and mask", xlabel="Tested source bits")
boundary.legend([Line2D([], [], ls="none", marker="o", color="#166d68"),
                 Line2D([], [], ls="none", marker="x", color="#a94043")],
                ["Passed","Stopped"], frameon=False, loc="upper center", bbox_to_anchor=(.5,1.01),
                ncol=2, fontsize=8)
for ax in (memory, boundary):
    ax.grid(axis="y", alpha=.2)
    ax.spines[["right","top"]].set_visible(False)
fig.savefig(here / "tree-capacity.png", dpi=160)
