"""Build a disposable worker with both scheduling policies in the same binary."""

from pathlib import Path
import sys
from build_forced import build


def edit(compact):
    path = compact / "monomial/tables/paths/ready.rs"
    s = path.read_text()
    k = "    if !(2..=32)"
    assert s.count(k) == 1
    path.write_text(
        s.replace(
            k,
            '    if std::env::var_os("QS_DISABLE_READY").is_some(){return None;}\n' + k,
        )
    )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    build(folder, edit)
    for name, policy in (
        ("old", "export QS_DISABLE_READY=1"),
        ("new", "unset QS_DISABLE_READY"),
    ):
        path = folder / name
        path.write_text(
            "#!/bin/sh\n" + policy + '\nexec "$(dirname "$0")/worker" "$@"\n'
        )
        path.chmod(0o755)
