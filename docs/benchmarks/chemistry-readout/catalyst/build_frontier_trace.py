"""Temporary worker to measure the contraction layout outside timing."""

from pathlib import Path
import sys
from build_trace import build, trace


def edit(compact):
    trace(compact)
    p = compact / "monomial/tables/paths/frontier.rs"
    s = p.read_text()
    k = "        debug_assert_eq!(active, 0);"
    assert s.count(k) == 1
    p.write_text(
        s.replace(
            k,
            k
            + '\n        eprintln!("frontier,{},{},{}",lanes,work,count*tables.len());',
        )
    )


if __name__ == "__main__":
    build(Path(sys.argv[1]), edit)
