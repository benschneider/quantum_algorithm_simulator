"""Report pins, sizes and per-pass prices for all previously declined networks."""

from pathlib import Path
import subprocess
import sys
import tempfile
from compare_pinned_axes import cases
from block_trials import addresses
from random_block_scaling import random_gates


def trace(worker, screen):
    print(
        "seed,pins,original,pinned,leaves,fallback_ns,order_limit,tried,valid,first_win,best_order,score12_ratio,best_ratio"
    )
    with tempfile.TemporaryDirectory() as tmp:
        g, q, out = [Path(tmp) / s for s in ("gates", "q", "out")]
        q.write_text("\n".join(map(str, addresses(22, 256, "scattered"))))
        for _, seed in cases(screen):
            g.write_text("\n".join(random_gates("shuffled", seed)))
            lines = subprocess.run(
                [worker, "22", g, q, out], text=True, capture_output=True, check=True
            ).stderr.splitlines()
            pins = 0
            seen = False
            for line in lines:
                if line.startswith("PINS,"):
                    pins = int(line.split(",")[1])
                if line.startswith("TRACE,"):
                    seen = True
                    print(f"{seed},{pins},{line.removeprefix('TRACE,')}")
            assert seen


if __name__ == "__main__":
    trace(*map(Path, sys.argv[1:]))
