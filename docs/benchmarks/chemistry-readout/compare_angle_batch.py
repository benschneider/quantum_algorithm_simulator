"""Compare independent angle frames under the same worker budget."""

import csv
import hashlib
import random
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def compare(worker, folder):
    refs = {}
    cases = []
    for n, width, count in [(28, 10, 67), (60, 12, 74)]:
        assert (folder / f"{n}.angles").stat().st_size == count * ((1 << width) - 1) * 8
        refs[n, "full"] = digest(folder / f"{n}.reference")
        for phase in ["bind", "full"]:
            for cap in [1, 2, 4, 8]:
                cases.append((n, width, count, phase, cap))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "round",
            "orbitals",
            "width",
            "trials",
            "phase",
            "cap",
            "mode",
            "ms",
            "peak_MiB",
            "cpu_ms",
            "digest",
        ]
    )
    rng = random.Random(311)
    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp) / "output"
        for i in range(4):
            rng.shuffle(cases)
            for n, width, count, phase, cap in cases:
                modes = ["reuse", "rebuild"]
                rng.shuffle(modes)
                for mode in modes:
                    reps = 1 if not i else 5 if phase == "bind" else 2
                    args = [
                        worker,
                        folder / f"{n}.angles",
                        str(width),
                        str(cap),
                        mode,
                        phase,
                        str(reps),
                    ]
                    if not i:
                        args.append(output)
                    row = subprocess.check_output(args, text=True).strip().split(",")
                    check = ""
                    if not i:
                        assert output.stat().st_size == count * (
                            16 * (1 << width)
                            if phase == "full"
                            else 4 * ((1 << width) - 1)
                        )
                        check = digest(output)
                        assert refs.setdefault((n, phase), check) == check
                        if phase == "full" and mode == "reuse" and cap == 8:
                            with (folder / f"{n}.batch").open("xb") as dst:
                                dst.write(output.read_bytes())
                    writer.writerow([i, n, width, count, phase, cap, mode, *row, check])
                    sys.stdout.flush()


if __name__ == "__main__":
    if sys.argv[1] in ("build", "build-shots"):
        sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
        from run import build

        target = Path(sys.argv[2]).resolve()
        target.mkdir(parents=True, exist_ok=True)
        source = "angle_batch.rs" if sys.argv[1] == "build" else "angle_batch_shots.rs"
        build(target, HERE / source, ("rayon", "libc"))
    else:
        compare(*map(Path, sys.argv[1:]))
