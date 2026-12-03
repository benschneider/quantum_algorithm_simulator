"""Compare ordered seeded shots from the public compact and dense reference paths."""
import argparse
import csv
import os
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--after", type=Path, default=HERE.parents[2] / "target/release/entropy-budget")
parser.add_argument("--before", type=Path, help="optional previous worker with auto-shots support")
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()
with (HERE.parent / "cz-tableau-graphs.csv").open() as f:
    masks = [r["mask_hex_lsb_first"] for r in csv.DictReader(f)]
env = dict(os.environ, RAYON_NUM_THREADS="1")
with args.output.open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(["edge_slots", "trial", "seed", "shots", "matched_in_order",
                     "before_matched_exact", "after_matched_exact"])
    for edges in (22, 24, 26):
        for trial in (0, 1):
            base = ["star-hh", str(edges), str(100 + edges), masks[trial], "5000000000"]
            def sample(binary, mode):
                return subprocess.check_output([str(binary.resolve()), *base, mode],
                                               env=env, text=True).splitlines()
            before = sample(args.before or args.after, "auto-shots" if args.before else "grouped-shots")
            after = sample(args.after, "auto-shots")
            exact = sample(args.after, "reference-shots")
            assert len(before) == len(after) == len(exact) == 768
            for start, seed in zip(range(0, 768, 256), (42, 53, 314159)):
                def matches(a, b):
                    return sum(a[i] == b[i] for i in range(start, start + 256))
                correct = matches(after, exact)
                writer.writerow([edges, trial, seed, 256, matches(before, after),
                                 matches(before, exact), correct])
                f.flush()
                assert correct == 256, (edges, trial, seed, correct)
