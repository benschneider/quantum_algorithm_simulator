"""Compare authored storage and measured RSS for the two operation layouts."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

here = Path(__file__).resolve().parent

def records(name):
    with (here / name).open() as source:
        return list(csv.DictReader(source))

profile = [r for r in records("tree-authored-profile.csv") if r["qubits"] == "6550000"]
fig, (heap, rss) = plt.subplots(1, 2, figsize=(10.2, 3.8), layout="constrained")
categories = [("Occupied gate slots", "occupied_gate_bytes", "#24736d"),
              ("Spare gate slots", "unused_gate_bytes", "#86b8ab"),
              ("Columns and metadata", None, "#e4b985")]
left = [0, 0]
for label, field, color in categories:
    values = [(int(r[field]) if field else int(r["authored_bytes"]) - int(r["occupied_gate_bytes"])
               - int(r["unused_gate_bytes"])) / 1e9 for r in profile]
    heap.barh([1, 0], values, left=left, color=color, label=label, height=.48)
    left = [a + b for a, b in zip(left, values)]
for y, end in zip([1, 0], left):
    heap.text(end + .05, y, f"{end:.3f}", va="center", fontsize=9)
heap.set(yticks=[1, 0], yticklabels=["Previous", "Compact"], xlim=(0, 4.25), ylim=(-.85, 1.6),
         xlabel="Live authored heap (decimal GB)", title="6.55 million qubits")
heap.legend(frameon=False, loc="lower left", fontsize=8)

for file, label, color, marker in [("tree-capacity.csv", "Previous", "#855122", "s"),
                                   ("tree-compact-capacity.csv", "Compact", "#16756c", "o")]:
    fits = defaultdict(list)
    stops = []
    for r in records(file):
        x = int(r["generator_bits"]) / 1e6
        y = int(r["peak_rss_bytes"]) / 1e9
        if r["status"] == "fits":
            fits[x].append(y)
        else:
            stops.append((x, y))
    xs = sorted(fits)
    rss.plot(xs, [median(fits[x]) for x in xs], color=color, lw=1.2, marker=marker, ms=3.5, label=label)
    if stops:
        rss.scatter(*zip(*stops), color=color, marker="x", s=22)
rss.axhline(5.0, color="#555555", lw=1, ls="--")
rss.set(ylim=(0,5.35), xlabel="Source entropy (million bits)", ylabel="Peak process RSS (decimal GB)",
        title="5 GB capacity sweep")
handles, labels = rss.get_legend_handles_labels()
handles.append(Line2D([], [], ls="none", marker="x", color="#555555"))
rss.legend(handles, labels + ["Trial stopped"], frameon=False, loc="lower right", fontsize=8)
for ax in [heap, rss]:
    ax.spines[["top", "right"]].set_visible(False)
fig.savefig(here / "authored-storage.png", dpi=160)
