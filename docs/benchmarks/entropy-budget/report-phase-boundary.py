"""Validate the matched production replays and plot process RSS for the 5 GB sweep."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
BUDGET = 5_000_000_000


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


rows = []
for latest, previous, count in [
    ("phase-entropy-replay.csv", "production-star-optimized.csv", 738),
    ("phase-entropy-wide.csv", "production-star-optimized-wide.csv", 36),
]:
    new, old = read(HERE / latest), read(HERE / previous)
    assert len(new) == len(old) == count
    for a, b in zip(new, old):
        assert all(a[k] == b[k] for k in (
            "family", "edge_slots", "entropy_bits", "trial", "status", "gates",
            "route", "amplitude_relative_error"))
    rows.extend(new)

extra = read(HERE / "phase-entropy-boundary.csv")
assert len(extra) == 230
rows += extra
groups = defaultdict(list)
for row in rows:
    assert int(row["budget_bytes"]) == BUDGET
    assert row["status"] in ("fits", "heap_guard", "rss_guard")
    if row["status"] == "fits":
        assert int(row["peak_rss_bytes"]) <= BUDGET
        assert float(row["amplitude_relative_error"]) < 1e-5
    else:
        assert not row["amplitude_relative_error"]
    groups[row["family"], int(row["edge_slots"]), int(row["entropy_bits"])].append(row)
for (_, _, bits), group in groups.items():
    assert sorted(int(r["trial"]) for r in group) == list(range(12 if bits else 1))

old_masks = read(HERE.parent / "cz-tableau-graphs.csv")
extensions = read(HERE / "phase-entropy-extra-masks.csv")
for r in extra:
    if r["status"] != "fits":
        continue
    trial, k = int(r["trial"]), int(r["entropy_bits"])
    low = int.from_bytes(bytes.fromhex(old_masks[trial]["mask_hex_lsb_first"]), "little")
    high = int.from_bytes(bytes.fromhex(extensions[trial]["extra_bits_lsb_first_hex"]), "little")
    draw = ((low % (1 << 5050)) | (high << 5050)) % (1 << k)
    gates = 100 + (draw % (1 << 100)).bit_count()
    if r["family"] == "star-hh":
        gates += int(r["edge_slots"]) + 2
    else:
        draw >>= 100
        while draw:
            gates += (0, 1, 2, 1)[draw & 3]
            draw >>= 2
        gates += r["family"] == "four-phase-h"
    assert int(r["gates"]) == gates

fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.35), layout="constrained")
for ax, series in [
    (left, [("graph-cz", "Clifford graph (CZ)", "#78529a", "s"),
            ("four-phase", "Four-phase graph", "#066766", "o"),
            ("four-phase-h", "Four-phase graph + H", "#bc720c", "x")]),
    (right, [("star", "Signed star", "#066766", "o"),
             ("star-hh", "Same star + two H", "#953954", "s")]),
]:
    for family, label, color, marker in series:
        points, stops = [], []
        for (name, edges, bits), group in groups.items():
            if name != family or (ax is right and not 122 <= bits <= 127):
                continue
            peaks = [int(r["peak_rss_bytes"]) / 1e6 for r in group if r["status"] == "fits"]
            if peaks:
                points.append((bits, median(peaks)))
            if len(peaks) != len(group):
                stops.append(bits)
        x, y = zip(*sorted(points))
        ax.plot(x, y, marker=marker, ms=5, lw=1.4, color=color, label=label)
        if stops:
            ax.scatter(stops, [BUDGET / 1e6] * len(stops), marker="x", c=color, s=60,
                       label="Allocation refused", zorder=4)
    ax.set_xlabel("Generator entropy (bits)")
    ax.set_ylabel("Median peak RSS (decimal MB)")
    ax.grid(axis="y", alpha=.2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8)
left.set(title="Graph families", ylim=(1.5, 5), xticks=[0, 2500, 5000, 7500, 10000])
right.axhline(5000, color="#666", lw=.7, ls="--")
right.set(title="Star memory boundary", yscale="log", ylim=(1.5, 8000),
          xticks=[122, 123, 124, 125, 126, 127])
right.set_yticks([2, 10, 100, 1000, 5000], labels=["2", "10", "100", "1,000", "5,000"])
fig.suptitle("100-qubit production simulation under a 5 GB cap", fontweight="bold")
fig.savefig(HERE / "phase-entropy-boundary.png", dpi=160)
