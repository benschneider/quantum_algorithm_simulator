"""Verify each distinct successful entropy trial independently and check its recorded digest."""
import argparse
import csv
import hashlib
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("trials", nargs="+", type=Path)
parser.add_argument("--evidence", type=Path, default=HERE.parents[2] / "target/tree-evidence")
parser.add_argument("--checker", type=Path, default=HERE.parents[2] / "target/release/tree_verify")
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()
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
                continue
            evidence = args.evidence / name
            data = evidence.read_bytes()
            assert hashlib.sha256(data).hexdigest() == digest, name
            header = data.splitlines()[0].decode().split()
            assert header == ["fixture", row["width"], row["route"], row["shots"], row["shot_seed"]], name
            command = [args.checker, evidence]
            if row["build"] == "after" and row["width"] == "500" and row["family"] == "tree" and row["shots"] == "256":
                command.append("--check-marginals")
            output = subprocess.check_output(command,text=True)
            result = dict(field.split("=") for field in output.split())
            assert result["ordered_shots"] == row["shots"]
            verified[key] = digest,result

assert verified
with args.output.open("w") as f:
    writer=csv.writer(f,lineterminator="\n")
    writer.writerow(["build","width","family","order","generator_bits","mask","shots","amplitudes","exact","zeros","max_relative","ordered_shots","marginals","evidence_sha256"])
    for key,(digest,result) in sorted(verified.items()):
        writer.writerow([*key,*[result[k] for k in ["amps","exact","zeros","max_relative","ordered_shots","marginals"]],digest])
print(f"Verified {len(verified)} distinct evidence files")
