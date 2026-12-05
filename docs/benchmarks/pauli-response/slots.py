"""Test lifetime packing on independently seeded shared-control circuits."""

from pathlib import Path
import sys
import tempfile

import joins
import reachable


def cases():
    for seed in (14009, 15013, 16007, 17011):
        for count, hubs in ((10, 1), (16, 2), (22, 3)):
            yield reachable.woven(
                count,
                hubs,
                seed,
                width=7,
                counts=[34] + [20] * (count - 1),
                heavy_last=True,
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        if sys.argv[1] == "deltas":
            joins.cases = cases
            joins.deltas(*sys.argv[2:], Path(tmp))
        elif sys.argv[1] == "profile":
            # The diagnostic emits the total and peak coordinate counts.
            import contextlib
            import io

            print("case,free,peak_live")
            for fixtures in (joins.cases, cases):
                lines = io.StringIO()
                with contextlib.redirect_stdout(lines):
                    reachable.run([sys.argv[2]], Path(tmp), True, fixtures=fixtures)
                for line in lines.getvalue().splitlines()[1:]:
                    print(line)
        else:
            reachable.run(sys.argv[1:], Path(tmp), False, fixtures=cases)
