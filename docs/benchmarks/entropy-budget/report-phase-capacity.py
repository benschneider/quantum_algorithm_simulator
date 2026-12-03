"""Plot the first 5 GB boundary for each of the two measured circuit families."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent

def read(name):
    with (HERE / name).open() as src:
        return list(csv.DictReader(src))

wide = read("phase-capacity.csv")
stars = read("five-h-boundary.csv")
assert len(wide) == len({(r["width"], r["mask"]) for r in wide})
assert all(int(r["generator_bits"]) == int(r["width"])**2 for r in wide)
for r in wide:
    if r["status"] == "fits":
        assert int(r["peak_rss_bytes"]) < 5e9 and int(r["forced_shots_checked"]) > 0

fig, (left, right) = plt.subplots(1, 2, figsize=(9.8, 3.9), layout="constrained", sharey=True)
def plot(ax, records, field, scale):
    values = defaultdict(list)
    blocked = []
    for r in records:
        x = int(r[field]) / scale
        if r["status"] == "fits":
            values[x].append(int(r["peak_rss_bytes"])/1e9)
        else:
            blocked.append(x)
    xs = sorted(values)
    ax.axhline(5.0, linestyle="--", color="#666666", lw=1.1)
    ax.plot(xs, [median(values[x]) for x in xs], "o-", color="#006c6a", ms=4, label="Completed, median peak RSS")
    ax.scatter(sorted(set(blocked)), [5]*len(set(blocked)), marker="x", c="#a03e50", s=52,
               label="Allocation refused at 5 GB", zorder=4)
    ax.grid(axis="y", alpha=.22)
    ax.set_ylim(0, 5.5)
    ax.spines[["top","right"]].set_visible(False)

plot(left, wide, "generator_bits", 1e6)
plot(right, [r for r in stars if int(r["entropy_bits"])], "entropy_bits", 1)
left.set(title="Four-phase graph · increasing width", xlabel="Generator entropy (million bits)",
         ylabel="Peak process memory (GB)")
right.set(title="Five-H star · fixed at 100 qubits", xlabel="Generator entropy (bits)", xticks=[125,126,127])
left.legend(frameon=False, loc="upper left", bbox_to_anchor=(0,0.89), fontsize=8)
fig.savefig(HERE / "phase-capacity.png", dpi=160)
