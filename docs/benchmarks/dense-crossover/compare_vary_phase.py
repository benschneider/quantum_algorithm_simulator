"""Change phase coefficients, query sets and topology within a process."""

import csv
import hashlib
from pathlib import Path
import sys
from compare_release import run


def compare(before, after):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("trial", "build", "step", "kind", "ms", "method", "digest"))
    ref = {}
    for trial in range(6):
        for build, binary in [("before", before), ("after", after)][
            :: 1 if trial % 2 == 0 else -1
        ]:
            rows, _ = run([binary], 4)
            assert len(rows) == 10
            for step, kind, t, method, raw in rows:
                data = bytes.fromhex(raw)
                assert ref.setdefault(kind, (method, data)) == (method, data)
                writer.writerow(
                    (
                        trial,
                        build,
                        step,
                        kind,
                        t,
                        method,
                        hashlib.sha256(data).hexdigest(),
                    )
                )
    assert ref["plain"][0] == "Blocks"
    assert len({ref[k][1] for k in ("first", "angle", "addresses", "changed")}) == 4
    assert ref["first"] == ref["back"] == ref["restored"]
    assert ref["more"] == ref["again"]


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
