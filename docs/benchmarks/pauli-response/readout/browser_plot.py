"""Compare typical and total time savings on the same near-switch workloads."""

import csv
from pathlib import Path
import matplotlib.pyplot as plt

root = Path(__file__).parent / "latent/taguchi"


def read(name, total=False):
    with open(root / name) as f:
        return {
            (r["browser"], r["phase"], r["kib"]): (
                100 * (1 - float(r["new_ms"]) / float(r["old_ms"]))
                if total
                else float(r["saving_pct"])
            )
            for r in csv.DictReader(f)
            if r["group"] == "eligible"
        }


confirm = read("browser_clean_summary.csv")
weighted = read("browser_clean_summary.csv", True)
fig, axes = plt.subplots(1, 2, figsize=(9, 4.25), sharey=True)
fig.subplots_adjust(top=0.76, bottom=0.32, left=0.1, right=0.97, wspace=0.13)
fig.suptitle(
    "Does delaying the lookup switch save time in browsers?", weight="bold", fontsize=14
)
for browser, ax in zip(["chrome", "safari"], axes):
    ax.set_title(browser.capitalize())
    for phase, color, dx, label in [
        ("first", "#146682", -0.17, "First call"),
        ("repeat", "#a9541a", 0.17, "Repeated calls"),
    ]:
        pos = [i + dx for i in range(3)]
        keys = [(browser, phase, k) for k in ("16", "128", "1024")]
        ax.bar(pos, [confirm[k] for k in keys], 0.30, color=color, label=label)
        ax.scatter(
            pos,
            [weighted[k] for k in keys],
            s=27,
            marker="D",
            facecolors="white",
            edgecolors="#262626",
            label="Total time" if phase == "repeat" else None,
            zorder=3,
        )
    ax.set_xticks(range(3), ["16 KiB\n8 cases", "128 KiB\n20 cases", "1 MiB\n36 cases"])
    ax.axhline(0, lw=0.8, color="#444")
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=0.22)
axes[0].set_ylabel("Time saved (%)")
fig.legend(
    *axes[0].get_legend_handles_labels(),
    loc="lower center",
    bbox_to_anchor=(0.5, 0.105),
    ncol=3,
    frameon=False,
)
fig.text(
    0.05,
    0.025,
    "Eligible workloads at 1.1× the original predicted switch. Bars show typical savings.\nDiamonds weight jobs by elapsed time. Positive values favor the frozen 1.25× estimate.",
    fontsize=9,
)
fig.savefig(root / "browser_map.png", dpi=145)
