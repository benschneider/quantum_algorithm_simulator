"""Compare eight grouped evolutions under a fixed eight-thread budget."""
import csv
import hashlib
import random
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compare(worker, single=False):
    rng = random.Random(197)
    refs = {}
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["round", "width", "family", "policy", "ms", "peak_MiB", "cpu_ms", "digest"])
    cases = [(n, f) for n in (15, 16, 17, 18) for f in ("real", "mixed", "matrix")]
    if single:
        cases = [(n, f) for n, f in cases if n in (17, 18)]
    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp) / "batch"
        for i in range(4):
            rng.shuffle(cases)
            for n, family in cases:
                policies = ["serial", "1x8", "2x4", "4x2", "8x1", "shared"]
                if single:
                    policies = ["serial", "2x1", "4x1", "8x1", "4x2"]
                rng.shuffle(policies)
                for policy in policies:
                    reps = 0 if i == 0 else 2 if n == 18 else 4
                    args = [worker, str(n), family, policy, str(reps)]
                    if not i:
                        args.append(output)
                    row = subprocess.check_output(args, text=True).strip().split(",")
                    digest = ""
                    if not i:
                        assert output.stat().st_size > 8 * 16 * 2**n
                        with output.open("rb") as f:
                            digest = hashlib.file_digest(f, "sha256").hexdigest()
                        assert refs.setdefault((n, family), digest) == digest, (n, family, policy)
                    writer.writerow([i, n, family, policy, *row, digest])
                    sys.stdout.flush()


if __name__ == "__main__":
    if sys.argv[1] == "build":
        sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
        from run import build
        target = Path(sys.argv[2]).resolve()
        target.mkdir(parents=True, exist_ok=True)
        build(target, HERE / "batch_workers.rs", ("libc", "rayon"))
    else:
        if sys.argv[2:] not in ([], ["--single"]):
            raise ValueError("expected a worker and optional --single")
        compare(Path(sys.argv[1]).resolve(), bool(sys.argv[2:]))
