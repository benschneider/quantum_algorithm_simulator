"""Plot H10 accuracy and refinement memory from the measured determinant sweep."""

import csv
from pathlib import Path
from statistics import median

import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent
with (here / "connected-ten-trials.csv").open() as f:
    rows = list(csv.DictReader(f))
fig, (error, memory) = plt.subplots(1, 2, figsize=(9.2, 3.9), layout="constrained")
for case, color in [("h10-0.8", "#00706e"), ("h10-1.6", "#ae4e16")]:
    series = [
        r
        for r in rows
        if r["case"] == case and r["method"] == "folded" and r["trial"] == "1"
    ]
    error.plot(
        [int(r["selected"]) for r in series],
        [float(r["gap_mEh"]) for r in series],
        color=color,
        marker="o",
        label=f"{case.split('-')[1]} Å spacing",
    )
error.axhline(1, color="#555d68", linestyle="--", lw=1)
error.text(260, 0.78, "1 mEh target", va="top", fontsize=8)
error.set(
    xscale="log",
    yscale="log",
    xlabel="Selected determinants",
    ylabel="Energy above full CI (millihartree)",
    title="Bond stretching changes the accuracy",
)
error.set_xticks([252, 1008, 4032], ["252", "1,008", "4,032"])
error.legend(frameon=False, fontsize=9)
for method, color, title in [
    ("connected", "#777c88", "Generated columns"),
    ("folded", "#006d77", "With spin exchange"),
]:
    series = [r for r in rows if r["case"] == "h10-1.6" and r["method"] == method]
    budgets = sorted({int(r["selected"]) for r in series})
    memory.plot(
        budgets,
        [
            median(float(r["peak_MiB"]) for r in series if int(r["selected"]) == n)
            for n in budgets
        ],
        color=color,
        marker="o",
        label=title,
    )
direct = median(
    float(r["peak_MiB"])
    for r in rows
    if r["case"] == "h10-1.6" and r["method"] == "direct-fci"
)
memory.axhline(direct, color="#814e83", linestyle="--", label="PySCF full CI")
memory.set(
    xscale="log",
    xlabel="Selected determinants",
    ylabel="Peak process memory (MiB)",
    title="Memory at 1.6 Å",
)
memory.set_xticks([252, 1008, 4032], ["252", "1,008", "4,032"])
memory.legend(frameon=False, fontsize=9)
for ax in (error, memory):
    ax.spines[["right", "top"]].set_visible(False)
fig.suptitle("Ten hydrogen atoms · 20 spin orbitals · STO-3G", fontsize=14)
fig.savefig(here / "h10-connected.png", dpi=150)
