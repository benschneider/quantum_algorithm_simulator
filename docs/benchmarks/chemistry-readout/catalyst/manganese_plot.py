"""Compare gas-phase electron detachment predictions and measured bands."""

import csv
from pathlib import Path
import matplotlib.pyplot as plt
from manganese_report import OBS, BASIS

root = Path(__file__).parent
with open(root / "manganese_gaps.csv") as f:
    rows = list(csv.DictReader(f))
fig, axes = plt.subplots(1, 2, figsize=(9, 4.6), sharey=True)
fig.suptitle(
    "Can a small electronic model reproduce the MnO₂⁻ spectrum?",
    weight="bold",
    fontsize=14,
)
fig.subplots_adjust(left=0.10, right=0.97, wspace=0.16, bottom=0.34, top=0.80)
for ax, key, value in zip(axes, ["B1", "B2"], OBS):
    for basis, ls in zip(BASIS, ["--", "-"]):
        for frame, color, marker in [
            ("relaxed", "#13617a", "o"),
            ("common", "#ad5521", "s"),
        ]:
            sub = [r for r in rows if r["basis"] == basis and r["frame"] == frame]
            label = f"{frame.capitalize()}, {basis[5:].upper()}"
            ax.plot(
                [int(r["orbitals"]) for r in sub],
                [float(r[key + "_eV"]) for r in sub],
                ls,
                marker=marker,
                color=color,
                label=label,
            )
    ax.axhline(value, color="#444", lw=1.3, label="Experiment")
    ax.axhspan(value - 0.02, value + 0.02, color="#444", alpha=0.22)
    ax.set_title(f"Quartet {key} · measured {value:.2f} eV", fontsize=11)
    ax.set_xlabel("Active orbitals")
    ax.set_xticks([6, 8, 9])
    ax.grid(axis="y", alpha=0.18)
    for sp in ax.spines.values():
        sp.set_visible(False)
axes[0].set_ylabel("Vertical detachment energy (eV)")
fig.legend(
    *axes[0].get_legend_handles_labels(),
    ncol=3,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.08),
    frameon=False,
    fontsize=9,
)
fig.text(
    0.05,
    0.025,
    "One fixed molecular geometry. Lines join computed values. Gray bands show reported ±0.02 eV uncertainty.",
    fontsize=9,
)
fig.savefig(root / "manganese.png", dpi=145)
