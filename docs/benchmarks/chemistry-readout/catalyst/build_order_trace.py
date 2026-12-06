"""Record residual table scopes before admission in a disposable worker."""

from pathlib import Path
import sys
from build_frontier_trace import build, edit


def scopes(compact):
    if "pack" in sys.argv[2:]:
        import subprocess

        patch = Path(__file__).with_name("pack_scopes.patch").resolve()
        subprocess.run(["git", "apply", str(patch)], cwd=compact.parents[4], check=True)
    edit(compact)
    p = compact / "monomial/tables/paths/factor.rs"
    s = p.read_text()
    key = "    Some((remaining, tables))"
    assert s.count(key) == 1
    p.write_text(
        s.replace(
            key,
            """    let masks=tables.iter().map(|t|t.masks.iter().fold(0,|a,b|a|b)&remaining).filter(|&m|m!=0).collect::<Vec<_>>();
    eprintln!("scopes,{:?}",masks);
"""
            + key,
        )
    )


if __name__ == "__main__":
    build(Path(sys.argv[1]), scopes)
