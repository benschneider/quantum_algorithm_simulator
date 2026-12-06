"""Record layout sizes in a separate diagnostic run."""

import csv
import sys
import tempfile
import subprocess
from separator_panel import fixtures

if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        [
            "width",
            "seed",
            "family",
            "batch",
            "route",
            "bits",
            "residual",
            "groups",
            "prep",
            "max_rank",
        ]
    )
    with tempfile.TemporaryDirectory() as td:
        for key, (path, _) in fixtures(td, "confirm").items():
            result = subprocess.run(
                [sys.argv[1], path, "auto"], check=True, capture_output=True
            )
            route = result.stdout.split(b",", 1)[0].decode()
            layout = result.stderr.decode().strip().split(",")
            meta = layout[1:] if layout[0] == "layout" else [""] * 5
            out.writerow([*key, route, *meta])
