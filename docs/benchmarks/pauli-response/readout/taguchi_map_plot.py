"""Static figure from the held-out measurements, without fitting a curve."""

import csv
from itertools import product
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm

ROOT = Path(__file__).parent / "latent/taguchi"


def read(name):
    with open(ROOT / name) as f:
        return list(csv.DictReader(f))


def gm(rows, k):
    return np.exp(np.mean([np.log(float(r[k])) for r in rows]))


def plot():
    rows = [r for r in read("map_cells.csv") if r["panel"] == "confirm"]
    conditions = list(product(["10", "13"], ["repeated", "scattered"], ["0.0", "0.04"]))
    labels = [f"{r}  /  {s}  /  {float(n):.0%}" for r, s, n in conditions]
    mat = []
    for key in conditions:
        part = [
            r for r in rows if tuple(r[k] for k in ("rank", "shape", "rate")) == key
        ]
        mat.append(
            [
                gm([r for r in part if float(r["mult"]) == m], "combined_ratio")
                for m in (0.8, 1, 1.25)
            ]
        )
    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(10, 4.5), gridspec_kw={"width_ratios": [1, 1.25]}
    )
    fig.subplots_adjust(wspace=0.35, left=0.175, right=0.97, top=0.76, bottom=0.24)
    ax.imshow(
        mat,
        aspect="auto",
        cmap="PuOr_r",
        norm=TwoSlopeNorm(vmin=0.45, vcenter=1, vmax=2.15),
    )
    ax.set_xticks(range(3), ["0.8×", "1.0×", "1.25×"])
    ax.set_yticks(range(8), labels, fontsize=9)
    for i, row in enumerate(mat):
        for j, val in enumerate(row):
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", color="#17232b")
    ax.set_title(
        "Combined time / best alternative\nRank, mask pattern and flip rate",
        loc="left",
        fontsize=11,
    )
    transfer = read("map_transfer_cells.csv")
    for label, name, color, marker in [
        ("old", "Original estimate", "#a75913", "o"),
        ("new", "Adjusted estimate", "#156081", "s"),
    ]:
        x = [0.6, 1.1, 1.4, 2.0]
        y = [
            100
            * (gm([r for r in transfer if float(r["mult"]) == m], label + "_ratio") - 1)
            for m in x
        ]
        bx.plot(x, y, marker=marker, label=name, color=color)
    bx.set_xticks(x, [f"{v}×" for v in x])
    bx.axhline(0, color="#555", lw=0.7)
    bx.set_title(
        "Extra time over best fixed method (%)\nFresh layouts, including decision time",
        loc="left",
        fontsize=11,
    )
    bx.legend(frameon=False, fontsize=9)
    for a in (ax, bx):
        a.set_xlabel("Shots / original predicted crossover")
        for spine in a.spines.values():
            spine.set_visible(False)
    fig.suptitle(
        "Where does building one sampling table pay off?",
        x=0.05,
        ha="left",
        fontsize=16,
        weight="bold",
    )
    fig.text(
        0.05,
        0.05,
        "Geometric means of per-case ratios. Left of figure, values below 1 favor the combined table.\nRight of figure, lines connect four measured shot levels. Lower is better. Native CPU, 1 MiB lookup allowance.",
        fontsize=9,
    )
    fig.savefig(ROOT / "map.png", dpi=140)


if __name__ == "__main__":
    plot()
