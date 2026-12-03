"""Plot observed mask-0 runtimes and RSS, including guarded process peaks."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

here = Path(__file__).resolve().parent
engines = {
    "quantsim": ("Quantsim auto", "#17569b", "o"),
    "aer_mps": ("Aer MPS", "#ce651e", "s"),
    "mqt_dd": ("MQT DDSIM", "#2d785a", "^"),
    "qulacs_dense": ("Qulacs dense", "#965297", "D"),
}
rows = []
for name in ("cycle-engine-trials.csv", "cycle-engine-extended.csv"):
    with (here / name).open() as f:
        rows.extend(r for r in csv.DictReader(f) if r["mask"] == "0")

fig, axes = plt.subplots(
    2, 2, figsize=(11, 6.6), sharex=True, sharey="row", layout="constrained"
)
for j, layout in enumerate(("natural", "shuffled")):
    axes[0, j].set_title(f"{layout.title()} wire order", loc="left")
    for i, (metric, scale) in enumerate(
        (("compute_s", 1000), ("peak_rss_bytes", 1e-6))
    ):
        ax = axes[i, j]
        ax.set(xscale="log", yscale="log")
        ax.grid(True, which="major", alpha=0.20)
        ax.spines[["top", "right"]].set_visible(False)
        for engine, (_, color, marker) in engines.items():
            groups = defaultdict(list)
            for r in rows:
                if r["engine"] == engine and r["layout"] == layout and r[metric]:
                    groups[int(r["qubits"]), r["status"] == "ok"].append(
                        float(r[metric]) * scale
                    )
            for (n, ok), vals in groups.items():
                if ok or i == 1:
                    values = [median(vals)] if ok else vals
                    ax.scatter(
                        [2 * n - 1] * len(values),
                        values,
                        marker=marker if ok else "x",
                        color=color,
                        s=30 if ok else 42,
                        alpha=0.87,
                    )
        if i == 1:
            ax.axhline(5000, linestyle="--", linewidth=1, color="#555555")
            ax.annotate(
                "5 GB guard",
                (0.97, 5000),
                xycoords=("axes fraction", "data"),
                xytext=(0, -4),
                textcoords="offset points",
                ha="right",
                va="top",
                fontsize=8,
                color="#555555",
            )
            ax.set_xlabel("Circuit source entropy (bits)")
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:,.0f}"))
axes[0, 0].set_ylabel("Simulator time (ms, log scale)")
axes[1, 0].set_ylabel("Peak process RSS (MB, log scale)")
handles = [
    Line2D([], [], linestyle="none", color=c, marker=m, label=name)
    for name, c, m in engines.values()
]
handles.append(
    Line2D(
        [],
        [],
        linestyle="none",
        color="#555555",
        marker="x",
        label="Stopped trial (RSS only)",
    )
)
fig.legend(handles=handles, loc="outside lower center", ncols=5, frameon=False)
fig.savefig(here / "cycle-engine-comparison.png", dpi=155)
