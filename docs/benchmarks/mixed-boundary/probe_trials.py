"""Benchmark the bounded timing probe against the static selector and both forced routes."""
import argparse
import csv
from pathlib import Path
import random
import statistics
import subprocess
import sys
import tempfile

from block_trials import addresses
from bulk_handoff import measure
from run import HERE, build, fixture

import numpy as np


# Fixed before timing. Seeds 619 and 947 were excluded from the previous experiment.
CASES = (
    (20, 5, 311, 256, "scattered"),
    (22, 5, 53, 4096, "clustered"),
    (22, 1, 53, 256, "scattered"),
    (22, 5, 53, 1, "scattered"),
    (22, 5, 311, 256, "scattered"),
    (20, 5, 619, 256, "scattered"),
    (22, 5, 619, 256, "scattered"),
    (20, 5, 947, 256, "scattered"),
    (22, 5, 947, 256, "scattered"),
    (22, 5, 947, 1024, "clustered"),
)
GUARDED_CASES = CASES + (
    (20, 5, 12011, 256, "scattered"),
    (22, 5, 12011, 256, "scattered"),
    (20, 5, 17027, 256, "scattered"),
    (22, 5, 17027, 256, "scattered"),
    (22, 5, 17027, 1024, "clustered"),
)
PRIOR_FIVE_ROUND_WINS = (
    (22, 5, 53, 256, "scattered"),
    (22, 5, 197, 256, "scattered"),
)
COLUMNS = (
    "qubits rounds seed gates addresses layout trial order mode route total_ms decision_ms "
    "eval_ms largest_block_bits estimated_block_ms estimated_dense_ms probe_ms probe_tasks "
    "coverage updated_block_ms native_peak_mib worker_rusage_peak_mib max_observed_peak_mib "
    "qulacs_max_abs_error auto_forced_bit_mismatches"
).split()


def trials(folder, worker, case, candidate):
    n, rounds, seed, count, layout = case
    prefix = len(fixture(n, seed, "terminal"))
    gates = fixture(n, seed, "mixed")[:prefix + rounds * (2 * n + n // 2)]
    gate_file, addr_file, ref_file = (folder / x for x in ("gates", "addresses", "oracle"))
    gate_file.write_text("\n".join(gates))
    addr_file.write_text("\n".join(map(str, addresses(n, count, layout))))
    subprocess.run([sys.executable, HERE / "run.py", "worker", str(n), gate_file,
                    addr_file, ref_file], check=True)
    reference = np.fromfile(ref_file, "<c16")
    assert reference.shape == (count,) and np.isfinite(reference).all()
    modes = ["blocks", "affine", "auto", candidate]
    random.Random(n + rounds + count + seed).shuffle(modes)
    for trial in range(1, 5):
        modes = modes[1:] + modes[:1]
        outputs, rows = {}, []
        for order, mode in enumerate(modes, 1):
            script = "probe_select.py" if mode == candidate else "block_select.py"
            dest = folder / f"out-{mode}"
            dest.unlink(missing_ok=True)
            cli_mode = mode + "-authored" if mode in ("auto", "blocks") else mode
            fields = measure([sys.executable, HERE / script, n, gate_file, addr_file,
                              dest, cli_mode, worker, prefix])
            route, total, decision, evaluation, bits, block_ms, dense_ms, native = fields[:8]
            timing = fields[8:-1] if mode == candidate else ("", "", "", "")
            assert len(timing) == 4, (script, fields)
            wrapper = fields[-1]
            assert route in ("affine", "blocks")
            if mode in ("blocks", "affine"):
                assert mode == route
            actual = np.fromfile(dest, "<c16")
            assert actual.shape == reference.shape
            error = np.max(np.abs(actual - reference))
            assert np.isfinite(error) and error < (1e-12 if route == "blocks" else 1e-7), (case, mode, error)
            outputs[mode] = actual
            rows.append([n, rounds, seed, len(gates), count, layout, trial, order,
                         mode, route, total, decision, evaluation, bits, block_ms, dense_ms,
                         *timing, native, wrapper, max(float(native), float(wrapper)), f"{error:.10g}"])
        for row in rows:
            mode, route = row[8:10]
            mismatches = ""
            if mode in ("auto", candidate):
                diff = outputs[mode].view("<u8") != outputs[route].view("<u8")
                mismatches = np.count_nonzero(diff.reshape(-1, 2).any(axis=1))
                assert mismatches == 0, (case, trial, mode, route, mismatches)
            row.append(mismatches)
        yield rows


def run_cases(file, folder, worker, cases, candidate):
    writer = csv.writer(file, lineterminator="\n")
    for case in cases:
        totals = {}
        for rows in trials(folder, worker, case, candidate):
            writer.writerows(rows)
            file.flush()
            for row in rows:
                totals.setdefault(row[8], []).append(float(row[10]))
            print("trial", case, rows[0][6], [(r[8], r[9], round(float(r[10]))) for r in rows], flush=True)
        print("median", case, {k: round(statistics.median(v), 2) for k, v in totals.items()}, flush=True)


def supplementary(output, guarded):
    # If the fixed fresh cases rarely exercise the band, select two more using
    # static model estimates alone. Never select seeds using either forced time.
    from block_select import dense_estimate_ms, select_plan
    from shared_tensor import network

    with output.open() as file:
        rows = list(csv.DictReader(file))
    fresh_seeds = (12011, 17027) if guarded else (619, 947)
    candidate = "guarded" if guarded else "probe"
    fresh_in_band = {(r["qubits"], r["seed"], r["addresses"], r["layout"]) for r in rows
                     if int(r["seed"]) in fresh_seeds and r["mode"] == candidate
                     and 2 / 3 <= float(r["estimated_block_ms"]) / float(r["estimated_dense_ms"]) <= 1.5}
    if len(fresh_in_band) >= 2:
        return []
    n, rounds, count, layout = 20, 5, 256, "scattered"
    queries = addresses(n, count, layout)
    cases = []
    needed = 2 - len(fresh_in_band) if guarded else 2
    for seed in (range(19110, 19141) if guarded else range(1201, 1251)):
        ops = fixture(n, seed, "mixed")
        depth = len(fixture(n, seed, "terminal"))
        ns, _, _ = select_plan(network(n, ops), queries)
        ratio = ns / (1e6 * dense_estimate_ms(n, len(ops) - depth))
        if 2 / 3 <= ratio <= 1.5:
            cases.append((n, rounds, seed, count, layout))
        if len(cases) == needed:
            break
    return cases


def warm_native(folder, worker):
    # Pay the new executable's first-launch cost outside all four guarded modes.
    n, seed = 18, 53
    prefix = fixture(n, seed, "terminal")
    gates = fixture(n, seed, "mixed")[:len(prefix) + 2 * n + n // 2]
    gate_file, addr_file = folder / "warm-gates", folder / "warm-address"
    gate_file.write_text("\n".join(gates))
    addr_file.write_text("0")
    measure([worker, n, gate_file, len(prefix), "affine", addr_file, folder / "warm-out"])


def eligible_cases():
    # Prospective validation of active probes. Select on the frozen static scores
    # and reachable model weight only, before either forced route is timed.
    from block_select import contraction_ns, dense_estimate_ms, select_plan
    from probe_select import reachable_work
    from shared_tensor import network

    n, rounds, count, layout = 20, 5, 256, "scattered"
    queries = addresses(n, count, layout)
    cases = []
    for seed in range(23000, 23201):
        ops = fixture(n, seed, "mixed")
        nodes = network(n, ops)
        depth = len(fixture(n, seed, "terminal"))
        dense_ms = dense_estimate_ms(n, len(ops) - depth)
        score, _, compiled, ranks, visits = select_plan(nodes, queries, include_visits=True)
        block_ms = score / 1e6
        if not 2 / 3 <= block_ms / dense_ms <= 1.5:
            continue
        program = compiled[0]
        costs = [contraction_ns((1 << ranks[left]) + (1 << ranks[right]) + (1 << ranks[idx]), macs)
                 for idx, (left, right, _, macs) in enumerate(program, len(nodes))]
        budget_ns = min(20e6, 0.025 * min(block_ms, dense_ms) * 1e6)
        if reachable_work(program, costs, visits, len(nodes), budget_ns) >= 0.5 * score:
            cases.append((n, rounds, seed, count, layout))
        if len(cases) == 3:
            break
    print("eligible cases", cases, flush=True)
    return cases


def main(output, guarded, eligible):
    candidate = "guarded" if guarded or eligible else "probe"
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        worker = build(folder, HERE / "bulk_handoff.rs", ("num_complex",))
        if guarded or eligible:
            warm_native(folder, worker)
        with output.open("w", newline="") as file:
            csv.writer(file, lineterminator="\n").writerow(COLUMNS)
            if eligible:
                run_cases(file, folder, worker, eligible_cases(), candidate)
                return
            run_cases(file, folder, worker, GUARDED_CASES if guarded else CASES, candidate)
        cases = supplementary(output, guarded)
        if guarded:
            cases.extend(PRIOR_FIVE_ROUND_WINS)
        if cases:
            with output.open("a", newline="") as file:
                run_cases(file, folder, worker, cases, candidate)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", nargs="?", type=Path)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--guarded", action="store_true", help="run the warmed, guarded validation")
    mode.add_argument("--eligible", action="store_true", help="screen fresh seeds for eligible guarded probes")
    args = p.parse_args()
    name = "eligible" if args.eligible else "guarded" if args.guarded else "probe"
    path = args.output or HERE / f"{name}-trials.csv"
    main(path, args.guarded, args.eligible)
