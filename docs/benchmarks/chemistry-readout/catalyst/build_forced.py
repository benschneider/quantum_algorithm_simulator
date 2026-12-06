"""Build a disposable worker with a benchmark-only solver override."""

import sys
import shutil
import tempfile
from pathlib import Path
from water_cycle import HERE
import run


def force(compact):
    path = compact / "monomial/tables/paths.rs"
    s = path.read_text()
    key = "    let plan = plan(c, depth)?;"
    assert s.count(key) == 1
    s = s.replace(
        key,
        """    let policy=std::env::var("QS_PATH_POLICY").unwrap();
if policy=="skip" {return None;}
"""
        + key,
    )
    i = s.index("    let allowed =", s.index(key))
    j = s.index(";", i) + 1
    s = (
        s[:i]
        + """    if policy=="trace" {eprint!("trace,{},",crate::grouped::estimated_factor_visits(c,depth));}
let allowed = (1usize << 22) / count;"""
        + s[j:]
    )
    key = "    let mut common = Vec::new();"
    assert s.count(key) == 1
    s = s.replace(
        key,
        """    if std::env::var("QS_PATH_POLICY").unwrap()=="trace"{
    eprintln!("{},{},{},{}",accepted,count,shared.len(),varying.len());
}
"""
        + key,
    )
    path.write_text(s)


def build(folder, edit=force):
    folder = folder.resolve()
    folder.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        core = Path("crates/quantsim_core")
        shutil.copytree(
            run.ROOT / core,
            root / core,
            ignore=shutil.ignore_patterns("target", ".git"),
        )
        edit(root / core / "src/core/compact")
        run.ROOT = root
        run.build(
            folder,
            HERE / "circuit_worker.rs",
            extra_crates=("libc", "rand", "serde_json"),
        )


if __name__ == "__main__":
    build(Path(sys.argv[1]))
