"""Verify both sweeps, aggregate completed workers, and plot observed process memory."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
LOW, HIGH = 250_000_000, 5_000_000_000
with (HERE / "trials.csv").open() as file:
    rows = list(csv.DictReader(file))

groups = defaultdict(list)
paired = defaultdict(dict)
for r in rows:
    budget, edges, entropy, trial = (int(r[key]) for key in ("budget_bytes","edge_slots","entropy_bits","trial"))
    family = r["family"]
    groups[budget, family, edges, entropy].append(r)
    if r["sweep"] == "original":
        paired[budget][family, edges, entropy, trial] = r
assert len(rows) == 1378
assert paired[LOW].keys() == paired[HIGH].keys() and len(paired[LOW]) == 640
for key, old in paired[LOW].items():
    new = paired[HIGH][key]
    if old["status"] == "fits":
        for col in ("route","gates","state_bytes","amplitude_relative_error"):
            assert new[col] == old[col], (key, col)
summary = {}
for key, group in groups.items():
    budget, family, edges, entropy = key
    assert sorted(int(r["trial"]) for r in group) == list(range(12 if entropy else 1))
    valid = [r for r in group if r["status"] == "fits"]
    statuses = Counter(r["status"] for r in group)
    assert set(statuses) <= {"fits","rss_guard","heap_guard"}
    assert all(int(r["peak_rss_bytes"]) <= budget for r in valid)
    assert all(float(r["amplitude_relative_error"]) < 1e-5 for r in valid)
    summary[key] = dict(budget_bytes=budget, family=family, edge_slots=edges, entropy_bits=entropy,
        trials=len(group), completions=len(valid), heap_guard= statuses["heap_guard"], rss_guard=statuses["rss_guard"],
        mean_peak_rss_MB=mean(int(r["peak_rss_bytes"]) for r in valid)/1e6 if valid else None,
        median_peak_rss_MB=median(int(r["peak_rss_bytes"]) for r in valid)/1e6 if valid else None,
        max_peak_rss_MB=max(int(r["peak_rss_bytes"]) for r in valid)/1e6 if valid else None,
        median_retained_heap_bytes=median(int(r["state_bytes"]) for r in valid) if valid else None,
        median_evolution_ms=median(int(r["evolution_ns"]) for r in valid)/1e6 if valid else None)
with (HERE / "summary.csv").open("w") as file:
    writer = csv.DictWriter(file, fieldnames=list(next(iter(summary.values()))), lineterminator="\n")
    writer.writeheader()
    writer.writerows(summary.values())

fig, (graph, star) = plt.subplots(1, 2, figsize=(10.5, 4.5))
fig.subplots_adjust(left=.08,right=.98,top=.81,bottom=.17,wspace=.29)
fig.suptitle("100-qubit entropy sweep under a 5 GB budget",weight="bold",fontsize=16)
for family, label, color in [("graph-cz","Direct CZ","#08786b"),("graph-hcxh","H–CX–H","#965589")]:
    points = sorted((k,v["median_peak_rss_MB"]) for (b,f,_,k),v in summary.items() if b==HIGH and f==family)
    graph.plot(*zip(*points),".-",label=label,color=color)
graph.set(title="Random graph states", xlabel="Generator entropy (bits)", ylabel="Median process peak (MB)", ylim=(0,5))
graph.legend(frameon=False)
for family,label,color in [("star","Star","#965589"),("chain","Chain","#08786b")]:
    points = sorted((k,v["median_peak_rss_MB"]) for (b,f,_,k),v in summary.items() if b==HIGH and f==family and 116<=k<=127 and v["completions"])
    star.plot(*zip(*points),"o-",label=label,color=color,ms=4)
for level,label in [(250,"250 MB"),(5000,"5 GB")]:
    star.axhline(level,color="#666",ls=":",lw=1)
    star.text(116,level*1.12,label,fontsize=9)
star.set(title="Signed phase interactions",xlabel="Generator entropy (bits)",ylabel="Median process peak (MB, log scale)",yscale="log",ylim=(1.5,9000),xticks=[116,118,120,122,124,126,127])
star.set_yticks([2,10,100,1000,5000],labels=["2","10","100","1,000","5,000"])
star.legend(frameon=False,loc="center right")
for ax in [graph,star]:
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.17)
fig.text(.08,.025,"Completed trials only. At 127 bits the star reached the allocation guard on all 12 masks.",fontsize=9)
fig.savefig(HERE/"memory-budget.png",dpi=170,facecolor="white")
