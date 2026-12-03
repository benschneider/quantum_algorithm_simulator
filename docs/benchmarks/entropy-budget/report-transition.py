"""Validate the matched sweep and plot medians across the twelve sign patterns."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
with (HERE / "transition-trials.csv").open() as f:
    rows = list(csv.DictReader(f))
samples = defaultdict(list)
for row in rows:
    key = int(row["edges"]), int(row["mask"]), row["compact"] == "true"
    samples[key].append(row)
edges = sorted({k[0] for k in samples})
assert edges == list(range(4, 21))
fields = ["build_ns", "lookup_256_ns", "first_256_shots_ns", "repeat_256_shots_ns"]
data = {}
for n in edges:
    for mask in range(12):
        for compact in (False, True):
            group = samples[n, mask, compact]
            assert [int(r["rep"]) for r in group] == list(range(5))
            assert all(float(r["scaled_error"]) < 1e-10 for r in group)
            stats = {f: median(int(r[f]) for r in group[1:]) / 1000 for f in fields}
            stats["combined"] = median(sum(int(r[f]) for f in fields[:3]) for r in group[1:]) / 1000
            stats["rss"] = int(group[0]["peak_rss_bytes"]) / 1e6
            data[n, mask, compact] = stats

fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), layout="constrained")
for ax, (field, label, units) in zip(axes, [
        ("build_ns", "Prepare the state", "µs"), ("combined", "Prepare + 256 lookups + 256 shots", "µs"),
        ("rss", "Peak process memory", "MB")]):
    for compact, color in [(False, "#a13e56"), (True, "#006e6a")]:
        values = [median(data[n, m, compact][field] for m in range(12)) for n in edges]
        ax.plot(edges, values, "o-", ms=3, color=color, label="Compact" if compact else "Dense")
    ax.axvline(16, ls=":", c="#555555", label="Current switch")
    ax.set(yscale="log", xlabel="Star edges", ylabel=units, title=label, xticks=[4, 8, 12, 16, 20])
    ax.grid(axis="y", alpha=.2)
axes[0].legend(frameon=False)
fig.suptitle("100-qubit signed star with H on the hub and one leaf")
fig.savefig(HERE / "transition-performance.png", dpi=150)

print("µs except RSS in MB. Each pair is dense/compact. Wins count masks where compact wins.")
for n in edges:
    def summary(field):
        pairs = [(data[n,m,False][field], data[n,m,True][field]) for m in range(12)]
        return "%.1f/%.1f (%d)" % (median(a for a,b in pairs), median(b for a,b in pairs),
                                   sum(b < a for a,b in pairs))
    print(n, *(summary(f) for f in [*fields, "combined", "rss"]))
print("Unique probes per route:", len(samples)//2*256)
print("Shot mismatches per route:", {compact:sum(int(v[0]["shot_diffs"]) for k,v in samples.items() if k[2] == compact) for compact in (False,True)})
print("Max scaled error:", max(float(r["scaled_error"]) for r in rows))
