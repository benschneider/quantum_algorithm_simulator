"""Check paired decisions and speed ratios using the recorded table counts."""

from statistics import median
import sys
from summarize_crossover import cells


def prediction(k, x, weight=2):
    w = k[0]
    old = x["work"] <= min(2 << w, 1 << 20)
    cost = weight * x["costed"] * (x["shared"] + (1 + x["paths"]) * x["varying"])
    return old, old or (cost <= x["visits"] and x["work"] <= 1 << 20)


def audit(path):
    samples = list(cells(path))
    ratios = []
    chosen = []
    skipped = []
    oldcorrect = newcorrect = 0
    for k, x, r, t, m in samples:
        if not x["paths"]:
            continue
        old, new = prediction(
            k, x, 3 if "conservative" in path or "final" in path else 2
        )
        forced = "force" in t
        if not forced:
            assert old == (r["old"] == "ConstrainedPaths"), (k, x, r)
            assert new == (r["new"] == "ConstrainedPaths"), (k, x, r)
        ratio = t["skip"] / t["force"] if forced else t["old"] / t["new"]
        oldcorrect += old == (ratio > 1)
        newcorrect += new == (ratio > 1)
        ratios.append(ratio)
        if new and not old:
            chosen.append((ratio, k))
        if not new:
            skipped.append((ratio, k))
    print(path, len(samples), len(ratios), "eligible", len(chosen), "extended")
    if "force" in samples[0][3]:
        print("faster selection", oldcorrect, newcorrect)
    if chosen:
        print(
            "extended median",
            median(v for v, k in chosen),
            "worst",
            min(chosen),
            "slower",
            sum(v < 1 for v, k in chosen),
        )
    if skipped:
        print("skipped median", median(v for v, k in skipped))


if __name__ == "__main__":
    for path in sys.argv[1:]:
        audit(path)
