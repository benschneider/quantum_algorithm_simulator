"""Verify each distinct successful entropy trial independently and check its recorded digest."""
import argparse
import csv
import hashlib
import subprocess
import sys
from pathlib import Path

def minimum_cycle_address(data):
    """Minimize the physical address over exterior-bit assignments by variable elimination."""
    signs = {}
    targets = set()
    edges = []
    for line in data.decode().splitlines():
        kind, *fields = line.split()
        if kind == "sign":
            q, sign = map(int, fields)
            signs[q] = sign
        elif kind == "target":
            targets.add(int(fields[0]))
        elif kind == "edge":
            edges.append(tuple(map(int, fields)))

    exterior = signs.keys() - targets
    neighbors = {q: [] for q in targets}
    for a, b, turn in edges:
        assert a in exterior or b in exterior
        if a in targets:
            neighbors[a].append((b, turn))
        if b in targets:
            neighbors[b].append((a, turn))

    def addresses(scope):
        values = [0]
        while scope:
            bit = scope & -scope
            values += [value | bit for value in values]
            scope ^= bit
        return values

    # Each table gives the smallest physical address contribution for its
    # controls. A target bit must be 1 exactly when its local phase is -1.
    factors = [(1 << q, {0: 0, 1 << q: 1 << q}) for q in exterior]
    for q, weighted in neighbors.items():
        scope = 0
        for control, _ in weighted:
            scope |= 1 << control
        costs = {}
        for value in addresses(scope):
            phase = 2 * signs[q] + sum(turn for c, turn in weighted if value & (1 << c))
            costs[value] = 1 << q if phase % 4 == 2 else 0
        factors.append((scope, costs))

    # Sum the affected factors and minimize over one control at a time.
    # Eliminate the smallest combined scope first to keep the tables small.
    while exterior:
        scopes = {q: 0 for q in exterior}
        for mask, _ in factors:
            for q in exterior:
                if mask & (1 << q):
                    scopes[q] |= mask
        q = min(exterior, key=lambda wire: (scopes[wire].bit_count(), wire))
        exterior.remove(q)
        bit = 1 << q
        affected = [(mask, costs) for mask, costs in factors if mask & bit]
        factors = [(mask, costs) for mask, costs in factors if not mask & bit]
        scope = scopes[q] ^ bit
        costs = {v: min(sum(table[(v | choice) & mask] for mask, table in affected)
                        for choice in (0, bit)) for v in addresses(scope)}
        factors.append((scope, costs))
    return sum(table[0] for _, table in factors)

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("trials", nargs="+", type=Path)
parser.add_argument("--evidence", type=Path, default=HERE.parents[2] / "target/tree-evidence")
parser.add_argument("--checker", type=Path, default=HERE.parents[2] / "target/release/tree_verify")
parser.add_argument("--output", type=Path, required=True)
parser.add_argument("--check-cycle-minima", action="store_true",
                    help="also check measured grouped minima on the alternating cycle fixtures")
parser.add_argument("--compare-shared-cdf", action="store_true",
                    help="compare old/new ordered shots, reporting drift from ideal integer CDF ranks")
parser.add_argument("--normalized-from", type=int, metavar="WIDTH",
                    help="with --compare-shared-cdf, require corrected amplitudes to agree with "
                         "the analytic reference within two binary64 epsilons from WIDTH")
args = parser.parse_args()
if args.normalized_from is not None and not args.compare_shared_cdf:
    parser.error("--normalized-from requires --compare-shared-cdf")
verified = {}
for trial_path in args.trials:
    with trial_path.open() as f:
        for row in csv.DictReader(f):
            if row["status"] != "fits":
                continue
            key = tuple(row[k] for k in ["build","width","family","order","generator_bits","mask","shots"])
            name = "-".join(key) + ".txt"
            digest = row["evidence_sha256"]
            if key in verified:
                assert verified[key][0] == digest, name
                if args.check_cycle_minima:
                    assert int(row["first_hex"], 16) == verified[key][1]["minimum"], name
                continue
            evidence = args.evidence / name
            data = evidence.read_bytes()
            assert hashlib.sha256(data).hexdigest() == digest, name
            header = data.splitlines()[0].decode().split()
            assert header == ["fixture", row["width"], row["route"], row["shots"], row["shot_seed"]], name
            command = [args.checker, evidence]
            if args.compare_shared_cdf:
                assert row["family"] == "shared" and row["route"] == "grouped"
                command.append("--compare-shared-cdf")
            if row["build"] == "after" and row["width"] == "500" and row["family"] == "tree" and row["shots"] == "256":
                command.append("--check-marginals")
            output = subprocess.check_output(command,text=True)
            result = dict(field.split("=") for field in output.split())
            assert result["ordered_shots"] == row["shots"]
            if args.check_cycle_minima:
                assert row["family"] in ("shared", "disjoint", "ring") and row["route"] == "grouped"
                result["minimum"] = minimum_cycle_address(data)
                assert result["minimum"] == int(row["first_hex"], 16), name
            verified[key] = digest,result

assert verified
if args.compare_shared_cdf:
    for key, (_, result) in verified.items():
        before = ("before", *key[1:])
        result["matched_before_shots"] = result["matched_before_amps"] = ""
        normalized = args.normalized_from is not None and int(key[1]) >= args.normalized_from
        if args.normalized_from is not None:
            assert before in verified and ("after", *key[1:]) in verified, key
        if before in verified:
            if not normalized:
                assert float(result["max_relative"]) < 1e-10, key
            elif key[0] == "after":
                assert float(result["max_relative"]) <= 2 * sys.float_info.epsilon, key
        if key[0] == "after" and before in verified:
            def readouts(k):
                path = args.evidence / ("-".join(k) + ".txt")
                lines = path.read_bytes().splitlines()
                return ([line for line in lines if not line.startswith((b"shot ", b"amp "))],
                        [line for line in lines if line.startswith(b"shot ")],
                        [line for line in lines if line.startswith(b"amp ")])
            prior_fixture, prior_shots, prior_amps = readouts(before)
            fixture, shots, amps = readouts(key)
            assert prior_fixture == fixture, key
            assert len(prior_shots) == int(key[-1]) and prior_shots == shots, key
            assert len(prior_amps) == len(amps) == int(result["amps"]), key
            assert all(a.split()[1] == b.split()[1] for a, b in zip(prior_amps, amps)), key
            matches = sum(a == b for a, b in zip(prior_amps, amps))
            if not normalized:
                assert matches == len(amps), key
            result["matched_before_shots"] = len(prior_shots)
            result["matched_before_amps"] = matches
with args.output.open("w") as f:
    writer=csv.writer(f,lineterminator="\n")
    columns = ["amps","exact","zeros","max_relative","ordered_shots","marginals"]
    header = ["build","width","family","order","generator_bits","mask","shots","amplitudes",*columns[1:]]
    if args.check_cycle_minima:
        columns.append("minimum")
        header.append("minimum_address_decimal")
    if args.compare_shared_cdf:
        columns.extend(["amplitude_scale", "reference_matches", "matched_before_shots", "matched_before_amps"])
        header.extend(["amplitude_scale", "ordered_reference_matches", "matched_before_shots", "matched_before_amplitudes"])
    writer.writerow([*header, "evidence_sha256"])
    for key,(digest,result) in sorted(verified.items()):
        writer.writerow([*key,*[result[k] for k in columns],digest])
print(f"Verified {len(verified)} distinct evidence files")
