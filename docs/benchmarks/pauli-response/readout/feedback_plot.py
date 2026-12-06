"""Compare fresh-shot gains and exact circuit failures across the two panels."""

import csv
from pathlib import Path
import matplotlib.pyplot as plt

root = Path(__file__).parent / "feedback"
fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.4))
fig.subplots_adjust(top=0.77, bottom=0.32, wspace=0.35)
fig.suptitle("Does one blind correction improve the echo?", fontsize=16, weight="bold")
for j, suffix in enumerate(["", "_repeat"]):
    with open(root / f"summary{suffix}.csv") as f:
        rows = list(csv.DictReader(f))
    for key, dx, color, name in [
        ("gain", -0.16, "#146682", "Corrected"),
        ("sham_gain", 0.16, "#a95822", "Uncorrected repeat"),
    ]:
        x = [i + dx + (j - 0.5) * 0.09 for i in range(3)]
        y = [float(r[key]) for r in rows]
        lower = [v - float(r[key + "_lo"]) for r, v in zip(rows, y)]
        upper = [float(r[key + "_hi"]) - v for r, v in zip(rows, y)]
        ax.errorbar(
            x,
            y,
            yerr=[lower, upper],
            fmt="o" if j == 0 else "s",
            markersize=4,
            color=color,
            capsize=2,
            label=name if not j else None,
        )
    for key, dx, color, name in [
        ("before_ideal", -0.14, "#676476", "Before"),
        ("after_ideal", 0.14, "#146682", "After"),
    ]:
        x = [i + dx + (j - 0.5) * 0.12 for i in range(3)]
        bx.bar(
            x,
            [10000 * (1 - float(r[key])) for r in rows],
            width=0.10,
            color=color,
            label=name if not j else None,
        )
for a in (ax, bx):
    a.set_xticks(range(3), ["30–90 mrad", "3–9 mrad", "Zero"])
    a.grid(axis="y", alpha=0.2)
    a.set_axisbelow(True)
    a.legend(frameon=False, fontsize=9)
    for sp in a.spines.values():
        sp.set_visible(False)
ax.axhline(0, color="#555", lw=0.7)
ax.set_title("Fresh noisy shots", loc="left")
ax.set_ylabel("Gain in returns (percentage points)")
bx.set_title("Exact circuit before readout noise", loc="left")
bx.set_ylabel("Expected failures per 10,000 runs")
fig.text(
    0.06,
    0.07,
    "Two independent panels per offset range. Left, higher is better. Bars on points show paired 95% bootstrap intervals.\nRight, lower is better. Each bar uses the exact return probability after a shot-based calibration or before correction.",
    fontsize=9,
)
fig.savefig(root / "feedback.png", dpi=145)
