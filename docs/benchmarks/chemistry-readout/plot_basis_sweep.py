"""Plot errors against the independent clamped-nuclei reference, in millihartree."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter


def plot(source, dest):
    with source.open() as f:
        rows = list(csv.DictReader(f))
    positions = range(len(rows))
    labels = [r["basis"].upper().replace("CC-PV", "cc-pV") for r in rows]
    endpoints = [
        max(abs(float(r["E_0.75_minus_BO_mEh"])), abs(float(r["E_1.50_minus_BO_mEh"])))
        for r in rows
    ]
    stretch = [abs(float(r["stretch_minus_BO_mEh"])) for r in rows]

    fig, ax = plt.subplots(figsize=(7.8, 4.0), layout="constrained")
    ax.set_title("H₂ stretch from 0.75 to 1.50 Å", loc="left", weight="bold")
    ax.set_ylabel("Absolute error (mEh, log scale)")
    ax.set_yscale("log")
    ax.plot(
        positions,
        endpoints,
        "o-",
        color="#346286",
        label="Larger of the two endpoint errors",
    )
    ax.plot(positions, stretch, "s-", color="#a45129", label="Stretch-energy error")
    ax.axhline(
        1.6, color="#585458", linestyle="--", label="Chemical accuracy (1.6 mEh)"
    )
    ax.set_xticks(positions, labels)
    ax.yaxis.set_major_locator(FixedLocator([0.01, 0.1, 1, 10, 100]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:g}"))
    ax.grid(axis="y", which="major", color="#dddddd", linewidth=0.7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(dest, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("image", type=Path)
    args = parser.parse_args()
    plot(args.csv, args.image)
