"""Run each timing in a fresh process, alternating engine order."""
import argparse
import os
from pathlib import Path
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("worker", type=Path)
parser.add_argument("output_dir", type=Path)
parser.add_argument("--repeats", type=int, default=5)
parser.add_argument("--verify-only", action="store_true")
parser.add_argument("--phase-gates", action="store_true", help="sweep Z/CZ/CCZ with backend-compatible sampling")
parser.add_argument("--check-original-order", action="store_true", help="verify the original 38 cases with backend-compatible draws")
args = parser.parse_args()
if args.phase_gates and args.check_original_order:
    parser.error("select one campaign")
args.output_dir.mkdir(exist_ok=True, parents=True)
env = {**os.environ, "RAYON_NUM_THREADS": "1"}
cases = [(n, rank, layout, "mixed") for n in (12, 16, 20)
         for rank in (3, 6, 9, 12, 15, 16) if rank <= n
         for layout in (0, 4517)]
cases += [(16, rank, layout, "local") for rank in (3, 9, 15) for layout in (0, 4517)]

prefix = "parity-rank"
candidate = "rank"
verification = "verify"
verify_header = "family,width,rank,layout,support,queries,auto_max_error,dense_max_error,global_shots_matching,shots,backend,auto_shots_on_support,group_order_shots_matching"
ordered_header = "family,width,rank,layout,auto_backend,rank_sampler,support,queries,physical_to_public_sign,auto_max_error,dense_max_error,shots_matching,shots"
if args.check_original_order:
    prefix = "parity-original-order"
    verification = "check-order"
    verify_header = ordered_header
if args.phase_gates:
    prefix = "parity-phase"
    candidate = "ordered"
    verification = "check-order"
    verify_header = ordered_header
    cases = [(n, rank, layout, family) for family in ("quadratic", "hybrid")
             for n in ((12, 20, 48) if family == "quadratic" else (12, 20))
             for rank in (3, 6, 12) for layout in (0, 4517)]
    # Repeat the original CCZ fixtures, including disconnected controls.
    cases += [(n, rank, layout, family)
              for n, rank, family in ((20, 6, "mixed"), (16, 15, "local"))
              for layout in (0, 4517)]


def run(case, mode):
    result = subprocess.run([args.worker.resolve(), *map(str, case), mode],
                            env=env, text=True, check=True, stdout=subprocess.PIPE,
                            timeout=120)
    return result.stdout.strip()


if not (args.verify_only or args.check_original_order):
    with (args.output_dir / f"{prefix}-trials.csv").open("x") as out:
        print("trial,family,width,rank,layout,gates,mode,backend,author_ms,build_ms,lookup_ms,sample_ms,total_ms,rss_bytes", file=out)
        for trial in range(args.repeats):
            for i, case in enumerate(cases):
                modes = ("auto", candidate) if (i+trial) % 2 == 0 else (candidate, "auto")
                for mode in modes:
                    print(trial+1, run(case, mode), sep=",", file=out, flush=True)

with (args.output_dir / f"{prefix}-verification.csv").open("x") as out:
    print(verify_header, file=out)
    for case in cases:
        print(run(case, verification), file=out, flush=True)
