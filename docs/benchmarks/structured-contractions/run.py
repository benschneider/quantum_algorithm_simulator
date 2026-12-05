"""Replay Fourier-window readout on authored Quantsim circuits in single-worker release mode."""

from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
from run import build, THREADS
import os


def run(path):
    cases = [
        (6, 4, 64),
        (12, 4, 16),
        (12, 64, 4096),
        (12, 4096, 256),
        (16, 4, 16),
        (16, 64, 256),
        (16, 4, 65536),
        (20, 4, 16),
        (20, 64, 256),
    ]
    with tempfile.TemporaryDirectory() as tmp, path.open("w") as out:
        program = build(Path(tmp), HERE / "probe.rs", extra_crates=("num_complex",))
        print(
            "wires,intervals,support,outputs,trial,public_ms,plan_ms,kernel_including_plan_ms,max_abs",
            file=out,
            flush=True,
        )
        for case in cases:
            for intervals in (2, 8):
                subprocess.run(
                    [program, *map(str, case), str(intervals)],
                    env=os.environ | THREADS,
                    stdout=out,
                    check=True,
                )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
