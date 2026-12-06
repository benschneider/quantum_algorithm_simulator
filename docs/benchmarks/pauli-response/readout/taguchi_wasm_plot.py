"""Plot observed policy costs at matched shot multiples for each budget."""

import csv
from pathlib import Path
import matplotlib.pyplot as plt

root = Path(__file__).parent / "latent/taguchi"
with open(root / "wasm_summary.csv") as f:
    data = {(r["kib"], r["block"], r["group"]): r for r in csv.DictReader(f)}
x = [0.6, 1.1, 1.4, 2.0]
fig, axes = plt.subplots(1, 3, figsize=(10, 4), sharey=True)
fig.subplots_adjust(left=0.08, right=0.98, top=0.75, bottom=0.33, wspace=0.16)
fig.suptitle(
    "Does the native setup estimate transfer to WebAssembly?",
    weight="bold",
    fontsize=15,
)
for kib, ax, title in zip(["16", "128", "1024"], axes, ["16 KiB", "128 KiB", "1 MiB"]):
    n = data[kib, "pooled", "1.1"]["cells"]
    ax.set_title(f"{title} · {n} workloads", fontsize=11)
    for key, label, color, marker in [
        ("old", "Original", "#a75913", "o"),
        ("new", "Frozen 1.25×", "#156081", "s"),
    ]:

        def vals(block):
            return [100 * (float(data[kib, block, str(m)][key + "_gm"]) - 1) for m in x]

        ax.plot(x, vals("pooled"), label=label, color=color, marker=marker)
        blocks = list(zip(*[vals(str(i)) for i in range(3)]))
        ax.vlines(
            x,
            [min(t) for t in blocks],
            [max(t) for t in blocks],
            color=color,
            alpha=0.5,
        )
    for s in ax.spines.values():
        s.set_visible(False)
    ax.grid(axis="y", alpha=0.2)
    ax.axhline(0, color="#777", lw=0.7)
    ax.set_xticks(x, [f"{m}×" for m in x])
axes[0].set_ylabel("Extra time over best fixed (%)")
axes[1].set_xlabel("Shots / original predicted crossover")
fig.legend(
    *axes[0].get_legend_handles_labels(),
    ncol=2,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.105),
    frameon=False,
)
fig.text(
    0.05,
    0.03,
    "Eligible workloads only. Geometric means of timed ratios, including selection. Points use pooled medians.\nVertical bars span the three process-block results. Lines join measured shot levels. Lower is better.",
    fontsize=9,
)
fig.savefig(root / "wasm_map.png", dpi=145)
