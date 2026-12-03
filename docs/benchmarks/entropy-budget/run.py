"""Replay the saved 100-wire graph, chain and star ensembles on macOS."""
import argparse
import csv
from pathlib import Path
import os
import tempfile

HERE = Path(__file__).resolve().parent
EXE = str(HERE.parents[2] / "target/release/entropy-budget")
ENV = dict(os.environ, RAYON_NUM_THREADS="1")
with (HERE.parent / "cz-tableau-graphs.csv").open() as file:
    masks = [r["mask_hex_lsb_first"] for r in csv.DictReader(file)]
assert len(masks) == 12

def original_points():
    for k in [0, 50, 100, 116, 132, 140, 144, 148, 152, 160, 180, 199, 512, 1024, 2500, 5050]:
        for family in ["graph-cz", "graph-hcxh"]:
            yield family, 4950, k
    for edges in [0, 4, 8, 12, 16, 18, 20, 21, 22, 23, 30, 64, 99]:
        yield "chain", edges, 100 + edges
        if edges <= 23:
            yield "star", edges, 100 + edges
    for edges in [22, 23]:
        yield "star", edges, 0

def run(family, edges, k, mask, budget):
    args = [EXE, family, str(edges), str(k), mask, str(budget)]
    with tempfile.TemporaryFile() as log:
        pid = os.posix_spawn(EXE, args, ENV, file_actions=[(os.POSIX_SPAWN_DUP2, log.fileno(), 1)])
        _, status, usage = os.wait4(pid, 0)
        code = os.waitstatus_to_exitcode(status)
        if code not in (0, 86, 87):
            raise RuntimeError((family, edges, k, code))
        log.seek(0)
        fields = log.read().decode().strip().split(",") if code == 0 else [""] * 6
    status = {0: "fits", 86: "heap_guard", 87: "rss_guard"}[code]
    if code == 0 and usage.ru_maxrss > budget:
        status = "over_budget"
    assert len(fields) == 6
    return [status, usage.ru_maxrss, *fields]

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--budget", type=int, choices=(250_000_000, 5_000_000_000))
parser.add_argument("--output", type=Path)
suite = parser.add_mutually_exclusive_group()
suite.add_argument("--two-h-replay", action="store_true", help="replay prior 5 GB cases and every star size with two final H gates")
suite.add_argument("--phase-boundary", action="store_true", help="test mixed stars and four-phase graphs at 5 GB")
suite.add_argument("--wide-stars", action="store_true", help="only replay 30-, 64- and 99-edge stars at 5 GB")
suite.add_argument("--five-h-boundary", action="store_true", help="test 25 to 27 edges with five final H gates")
args = parser.parse_args()
if (args.wide_stars or args.phase_boundary or args.two_h_replay or args.five_h_boundary) and args.budget != 5_000_000_000:
    parser.error("this extension requires --budget 5000000000")
if args.budget and args.output is None:
    parser.error("choose an output file for a single-budget replay")

if args.phase_boundary or args.two_h_replay:
    with (HERE / "phase-entropy-extra-masks.csv").open() as file:
        extra_rows = list(csv.DictReader(file))
    assert [int(r["trial"]) for r in extra_rows] == list(range(len(masks)))
    # The old mask has six padding bits in its final byte. Concatenate at
    # the bit boundary so that draws 0..5049 reproduce the original stream.
    def join_mask(old, extra):
        low = int.from_bytes(bytes.fromhex(old), "little") & ((1 << 5050) - 1)
        high = int.from_bytes(bytes.fromhex(extra), "little")
        assert high.bit_length() <= 4950
        return (low | high << 5050).to_bytes(1250, "little").hex()
    extended_masks = [join_mask(m, r["extra_bits_lsb_first_hex"]) for m, r in zip(masks, extra_rows)]

with (args.output or HERE / "trials.csv").open("w") as out:
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["budget_bytes", "sweep", "family", "edge_slots", "entropy_bits", "trial",
                     "status", "peak_rss_bytes", "route", "gates", "state_bytes",
                     "peak_evolution_heap_bytes", "amplitude_relative_error", "evolution_ns"])
    for budget in ([args.budget] if args.budget else [250_000_000, 5_000_000_000]):
        cases = [("original", *point) for point in original_points()]
        if budget == 5_000_000_000:
            for edges in range(24, 28):
                cases.append(("extension", "star", edges, 100 + edges))
                cases.append(("extension", "chain", edges, 100 + edges))
            cases += [("extension", "star", edges, 0) for edges in (26, 27)]
        wide = [("wide-stars", "star", edges, 100 + edges) for edges in (30, 64, 99)]
        if args.wide_stars:
            cases = wide
        if args.phase_boundary or args.two_h_replay:
            boundary = [("four-phase", family, 4950, bits)
                     for bits in (199, 512, 1024, 2500, 5050, 7500, 10000)
                     for family in ("four-phase", "four-phase-h")]
            boundary += [("interference", "star-hh", edges, 100 + edges)
                      for edges in (22, 24, 25, 26, 27)]
            boundary += [("fixed", "star-hh", edges, 0) for edges in (26, 27)]
            if args.two_h_replay:
                cases += wide + boundary
                measured = {(edges, k) for _, family, edges, k in boundary if family == "star-hh"}
                cases += [("two-h-extension", "star-hh", edges, k)
                          for edges in range(1, 100) for k in (100 + edges, 0)
                          if (edges, k) not in measured]
            else:
                cases = boundary
        if args.five_h_boundary:
            cases = [("five-h-boundary", "star-five-h", edges, k)
                     for edges in (25, 26, 27) for k in (100 + edges, 0)]
        for sweep, family, edges, k in cases:
            source = extended_masks if sweep in ("four-phase", "interference", "fixed") else masks
            for i, mask in enumerate(source if k else source[:1]):
                writer.writerow([budget, sweep, family, edges, k, i, *run(family, edges, k, mask, budget)])
                out.flush()
