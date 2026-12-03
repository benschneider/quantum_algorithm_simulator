"""Compare signed graph and final-H prefixes using fresh macOS workers."""
import argparse
import csv
import itertools
import os
from pathlib import Path
import random
import sys
import tempfile

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--before", type=Path, help="matched binary linked against prior signed-star implementation")
parser.add_argument("--after", type=Path, default=HERE.parents[2] / "target/release/qdd-order")
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()
assert sys.platform == "darwin", "ru_maxrss units here are macOS bytes"
with (HERE.parent / "cz-tableau-graphs.csv").open() as source:
    masks = [r["mask_hex_lsb_first"] for r in csv.DictReader(source)]
seeds = [53, 103, 197, 311, 509]
binaries = {"after": str(args.after.resolve())}
if args.before:
    binaries["before"] = str(args.before.resolve())
env = dict(os.environ, RAYON_NUM_THREADS="1")


def run(binary, case, width, verify):
    family, mask, step = case
    cmd = [binary, family, str(width), str(seeds[mask]), masks[mask],
           "phase-graph", step, "verify" if verify else "time"]
    with tempfile.TemporaryFile() as out:
        pid = os.posix_spawn(binary, cmd, env, file_actions=[(os.POSIX_SPAWN_DUP2, out.fileno(), 1)])
        _, status, usage = os.wait4(pid, 0)
        code = os.waitstatus_to_exitcode(status)
        if code in (86, 87):
            return ("heap_guard" if code == 86 else "rss_guard"), usage.ru_maxrss, []
        if code:
            raise RuntimeError((case, width, code))
        out.seek(0)
        return "ok", usage.ru_maxrss, out.read().decode().strip().split(",")


cases = list(itertools.product(["star-low", "chain", "random-graph"], range(5), ["diag", "h"]))
with args.output.open("w", newline="") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["version", "wires", "layout", "mask", "seed", "last_gate", "trial",
                     "status", "peak_rss_bytes", "route", "plan_ns", "total_ns",
                     "amplitudes_checked", "max_scaled_error", "oracle_shots", "seeded_digest"])
    for rep in range(4):
        random.Random(901 + rep).shuffle(cases)
        for case in cases:
            family, mask, step = case
            order = list(binaries)
            if (rep + mask + ["star-low", "chain", "random-graph"].index(family) + (step == "h")) % 2:
                order.reverse()
            for label in order:
                status, rss, fields = run(binaries[label], case, 100, False)
                writer.writerow([label, 100, family, mask, seeds[mask], step, rep + 1, status, rss,
                                 *(fields or ["", "", ""]), "", "", "", ""])
    digests = {}
    for width in [12, 18, 100]:
        for case in cases:
            family, mask, step = case
            for label, binary in binaries.items():
                status, _, fields = run(binary, case, width, True)
                if status == "ok":
                    route, count, err, shots, digest = fields
                    prior = digests.setdefault((width, case), digest)
                    assert digest == prior, (width, case, prior, digest)
                    writer.writerow([label, width, family, mask, seeds[mask], step, "verify", status,
                                     "", route, "", "", count, err, shots, digest])
                else:
                    writer.writerow([label, width, family, mask, seeds[mask], step, "verify", status,
                                     "", "", "", "", "", "", "", ""])
