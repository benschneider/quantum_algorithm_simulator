"""Run the matched grouped-state sampling sweep, separately measuring retained heap."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SCRATCH = ROOT / "target/grouped-cdf-bench"
ENV = dict(os.environ, RAYON_NUM_THREADS="8", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--fixtures", type=Path, default=ROOT / "target/norm-method")
parser.add_argument("--output-dir", type=Path, default=HERE)
parser.add_argument("--trials", type=int, default=7)
args = parser.parse_args()
if sys.platform != "darwin":
    parser.error("this driver records macOS wait4 peak RSS in bytes")
if args.trials < 1:
    parser.error("expected at least one trial")
args.output_dir.mkdir(parents=True, exist_ok=True)


def measure(label, fixture, batches, evidence, wide=False, meter=False):
    exe = SCRATCH / (label + ("-meter" if meter else ""))
    command = [str(exe), str(fixture), str(batches), str(evidence)]
    if wide:
        command.append("verify-wide")
    with tempfile.TemporaryFile() as stdout, tempfile.TemporaryFile() as stderr:
        start = time.perf_counter_ns()
        pid = os.posix_spawn(command[0], command, ENV, file_actions=[
            (os.POSIX_SPAWN_DUP2, stdout.fileno(), 1),
            (os.POSIX_SPAWN_DUP2, stderr.fileno(), 2),
        ])
        _, status, usage = os.wait4(pid, 0)
        process_ns = time.perf_counter_ns() - start
        if status:
            stderr.seek(0)
            raise RuntimeError((command, stderr.read().decode()))
        stdout.seek(0)
        head, *body = stdout.read().splitlines()
    evolution_ns, retained, peak = map(int, head.split())
    elapsed = list(map(int, body))
    assert len(elapsed) == batches
    data = evidence.read_bytes()
    assert len(data) == batches * 256 * 16
    return data, evolution_ns, elapsed, process_ns, usage.ru_maxrss, retained, peak


def fixture(seed):
    return args.fixtures / f"seed{seed}" / "target/comparison-v044/22.ops"


def sha(data):
    return hashlib.sha256(data).hexdigest()


with tempfile.TemporaryDirectory(dir=SCRATCH) as temp:
    evidence = Path(temp) / "shots.bin"
    with (args.output_dir / "timings.csv").open("w", buffering=1) as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow("trial batches implementation evolution_ns first_batch_ns following_batches_ns sampling_ns prepare_and_sample_ns process_ns peak_rss_bytes shots_sha256".split())
        for trial in range(args.trials):
            # Rotate workload order and alternate which worker is measured first.
            for offset in range(3):
                batches = [1, 4, 16][(trial + offset) % 3]
                expected = None
                order = ("before", "after") if (trial + offset) % 2 == 0 else ("after", "before")
                for label in order:
                    shots, evolution, elapsed, wall, rss, _, _ = measure(label, fixture(53), batches, evidence)
                    if expected is None:
                        expected = shots
                    assert shots == expected
                    sampled = sum(elapsed)
                    writer.writerow([trial + 1, batches, label, evolution, elapsed[0], sampled - elapsed[0],
                                     sampled, evolution + sampled, wall, rss, sha(shots)])
            print(f"timing trial {trial + 1}/{args.trials} passed", flush=True)

    with (args.output_dir / "allocations.csv").open("w") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow("trial batches implementation retained_sampling_bytes peak_extra_sampling_bytes".split())
        for trial in range(3):
            for batches in (1, 4, 16):
                for label in ("before", "after"):
                    *_, retained, peak = measure(label, fixture(53), batches, evidence, meter=True)
                    writer.writerow([trial + 1, batches, label, retained, peak])

    with (args.output_dir / "checks.csv").open("w") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow("base_seed fixture_sha256 batches shots_per_batch first_seed last_seed ordered_shots wide_equivalent shots_sha256".split())
        for seed in (53, 103, 197):
            path = fixture(seed)
            before = measure("before", path, 16, evidence, wide=True)[0]
            after = measure("after", path, 16, evidence, wide=True)[0]
            assert before == after
            writer.writerow([seed, sha(path.read_bytes()), 16, 256, 42, 57, len(after) // 16, True, sha(after)])
