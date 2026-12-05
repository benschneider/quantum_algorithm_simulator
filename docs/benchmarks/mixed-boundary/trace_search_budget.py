"""Report search counts and cost estimates from the instrumented lookup worker."""

import subprocess
import sys
from pathlib import Path
import tempfile
from block_trials import addresses
from random_block_scaling import random_gates


def trace(worker, seeds=(701, 809, 997, *range(1200, 1212), *range(1300, 1316))):
    print(
        "seed,retry,leaves,fallback_ns,order_limit,tried,valid,first_win,best_order,score12_ratio,best_ratio"
    )
    with tempfile.TemporaryDirectory() as tmp:
        g, q, out = [Path(tmp) / s for s in ("gates", "q", "out")]
        q.write_text("\n".join(map(str, addresses(22, 256, "scattered"))))
        for seed in seeds:
            g.write_text("\n".join(random_gates("shuffled", seed)))
            lines = subprocess.run(
                [worker, "22", g, q, out], text=True, capture_output=True, check=True
            ).stderr.splitlines()
            traces = [
                line.removeprefix("TRACE,")
                for line in lines
                if line.startswith("TRACE,")
            ]
            assert traces, seed
            for line in traces:
                print(f"{seed},{line}")


if __name__ == "__main__":
    if len(sys.argv) == 4:
        trace(Path(sys.argv[1]), range(int(sys.argv[2]), int(sys.argv[3])))
    else:
        trace(Path(sys.argv[1]))
