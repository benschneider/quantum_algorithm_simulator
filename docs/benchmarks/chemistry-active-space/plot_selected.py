"""Plot measured H6 errors through the first sampled basis below 1 mEh."""

import csv
from pathlib import Path

import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent
with (here / "selected.csv").open() as f:
    rows = list(csv.DictReader(f))

fig, axes = plt.subplots(1, 2, figsize=(8, 3.7), sharey=True, layout="constrained")
for ax, spacing in zip(axes, ["0.8", "1.6"]):
    ax.axhline(1, color="#495566", lw=1, ls="--")
    ax.set_title(f"H₆ at {spacing} Å")
    for rule, label, color in [
        ("residual", "Largest omitted coupling", "#006d77"),
        ("diagonal", "Lowest diagonal energy", "#ad4b1a"),
    ]:
        counts, errors = [], []
        for r in rows:
            if (r["atoms"], r["spacing_A"], r["selection"]) == ("6", spacing, rule):
                counts.append(int(r["determinants"]))
                errors.append(1000 * float(r["gap_Eh"]))
                if errors[-1] < 1:
                    break
        shown = [max(0.15, error) for error in errors]
        ax.semilogy(counts, shown, color=color, marker="o", ms=3, label=label)
        if errors[-1] < 0.15:
            ax.plot(counts[-1], shown[-1], marker="v", color=color)
        ax.annotate(str(counts[-1]), (counts[-1], shown[-1]), xytext=(-3, 5),
                    ha="right", textcoords="offset points", color=color)
    ax.set_xlim(0, 210)
    ax.set_ylim(0.1, 400)
    ax.set_xlabel("Determinants in even sector (of 200)")
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("Energy above full CI (millihartree)")
axes[0].legend(frameon=False, fontsize=8)
fig.savefig(here / "hydrogen-selection.png", dpi=160)
