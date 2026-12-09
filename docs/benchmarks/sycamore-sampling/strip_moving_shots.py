"""Generate unrestricted moving-strip shots without opening any ideal probabilities."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

from depth_reference import DIGEST, load_circuit
from strip_full import CAP, LIMIT, SHOTS, guarded_worker, peak_rss, sample, sampler_control
from strip_window_full import single_thread_env


def generate(source, destination):
    from strip_moving import evolve_moving

    start = time.perf_counter()
    wires, moments = load_circuit(source)
    groups = [sorted((q for q in wires if q.col == c), key=lambda q: q.row)
              for c in sorted({q.col for q in wires})]
    state, info = evolve_moving(groups, moments, CAP)
    evolved = time.perf_counter()
    group_ids = [[wires.index(w) for w in group] for group in state.groups]
    result = sample(state, group_ids, 1800, destination)
    end = time.perf_counter()
    if result["shots"] != SHOTS:
        raise RuntimeError("sampling budget did not permit the requested batch")
    digest = hashlib.sha256()
    count = 0
    with destination.open("rb") as handle:
        for line in handle:
            if len(line) != len(wires) + 1 or line[-1:] != b"\n" or line[:-1].strip(b"01"):
                raise ValueError("malformed shot")
            digest.update(line)
            count += 1
    if count != SHOTS or digest.hexdigest() != result["shots_sha256_q0_first_lf"]:
        raise ValueError("read-back verification failed")
    return dict(source_sha256=DIGEST, qubits=len(wires), moments=len(moments), cap=CAP, planner=info,
                groups_zero_based_q0_first=group_ids, load_and_evolve_seconds=evolved-start,
                sample_seconds_including_pilot=end-evolved, sample=result, verified_shots=count,
                sampler_control=sampler_control(), peak_rss_bytes=peak_rss(), limit_bytes=LIMIT,
                ideal_full_distribution_xeb=None)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("destination", type=Path)
    p.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.destination.exists():
        p.error("choose a fresh destination")
    if args.worker:
        report = generate(args.source, args.destination)
    else:
        report = guarded_worker([sys.executable, __file__, str(args.source), str(args.destination),
                                 "--worker"], single_thread_env())
    print(json.dumps(report, indent=2, allow_nan=False))
