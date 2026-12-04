"""Check the current bounded public amplitude API on the hierarchy controls."""

import csv
import hashlib
from pathlib import Path
import struct
import sys
import tempfile

from bench import compile_tree, evaluate_tree, fixture, tree
from native_trials import run_one, to_complex
from probe import gate_lines


def main(worker, output):
    import subprocess

    assert subprocess.check_output([worker, "--heap-cap"], text=True).strip() == str(
        256 * 1024**2
    )
    with tempfile.TemporaryDirectory() as d, output.open("w", newline="") as stream:
        d = Path(d)
        gates, addresses, result = (
            d / name for name in ("gates", "addresses", "result")
        )
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            "wires order gates trial status route api_ms process_ms peak_MiB max_abs worker_sha256".split()
        )
        build = hashlib.sha256(worker.read_bytes()).hexdigest()
        for n in (16, 64, 128):
            witness = None
            for order in ("wire", "shuffled"):
                rows, phase, ys, *_ = fixture("cotree", n, 42, order)
                ops = gate_lines(rows, phase)
                gates.write_text("\n".join(ops))
                addresses.write_text("\n".join(map(str, ys)))
                plan, _, _ = compile_tree(rows, tree(rows, (1 << n) - 1))
                coefficients = [tuple(evaluate_tree(plan, phase, y)[0]) for y in ys]
                if witness is not None:
                    assert coefficients == witness
                witness = coefficients
                expected = [to_complex(v, 2 * n) for v in coefficients]
                for i in range(3):
                    status, route, ms, elapsed, rss, data = run_one(
                        worker, n, gates, addresses, result
                    )
                    error = ""
                    if data is not None:
                        actual = [
                            complex(a, b) for a, b in struct.iter_unpack("<dd", data)
                        ]
                        assert len(actual) == len(expected)
                        error = max(abs(a - b) for a, b in zip(actual, expected))
                        assert error < 1e-8
                    writer.writerow(
                        [
                            n,
                            order,
                            len(ops),
                            i + 1,
                            status,
                            route,
                            ms,
                            elapsed,
                            rss,
                            error,
                            build,
                        ]
                    )
                    stream.flush()


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
