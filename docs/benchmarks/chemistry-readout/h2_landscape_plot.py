"""Plot saved H2 energy evaluations and shot noise."""

from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent


def load(name):
    return np.genfromtxt(
        root / f"h2-landscape-{name}.csv",
        delimiter=",",
        names=True,
        dtype=None,
        encoding="utf8",
    )


p = load("points")
s = load("summary")
fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), layout="constrained")
for ax, r in zip(axes[:2], [0.75, 2.85]):
    q = p[(p["angstrom"] == r) & (p["point"] == "grid")]
    x = q["theta"] / np.pi
    ax.plot(x, q["direct"], color="#173f56", lw=2, label="Direct")
    ax.plot(
        x[::4],
        q["gate"][::4],
        linestyle="",
        marker="o",
        markersize=6,
        mfc="none",
        mec="#107966",
        label="Gate expectation",
    )
    ax.scatter(
        x,
        q["sample4096_first"],
        s=9,
        color="#df6b25",
        label="Sampled, one repeat",
        zorder=3,
    )
    ax.set(
        xlabel="Trial angle (multiples of π)",
        ylabel="Energy (hartree)",
        title=f"H₂ at {r:.2f} Å",
    )
axes[0].legend(fontsize=8, frameon=False)
ax = axes[2]
ns = np.unique(s["shots_per_setting"])
for col, style, color, label in [
    ("grid_rmse", "o-", "#df6b25", "Sampled"),
    ("predicted_grid_rmse", "x--", "#173f56", "Predicted"),
]:
    ys = [np.sqrt(np.mean(s[col][s["shots_per_setting"] == n] ** 2)) * 1000 for n in ns]
    ax.plot(ns, ys, style, color=color, label=label)
ax.set_xscale("log", base=2)
ax.set_xticks(ns, [str(n) for n in ns])
ax.set(
    xlabel="Shots per measurement setting",
    ylabel="RMS energy error (millihartree)",
    title="All nine bond lengths",
    ylim=(0, 33),
)
ax.legend(fontsize=8, frameon=False)
for ax in axes:
    ax.spines[["right", "top"]].set_visible(False)
    ax.grid(axis="y", alpha=0.18)
fig.savefig(root / "h2-landscape.png", dpi=150)
