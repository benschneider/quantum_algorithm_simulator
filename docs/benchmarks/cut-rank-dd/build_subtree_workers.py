"""Build isolated direct, exact-value-dictionary, and public structural-sharing controls."""

import argparse
from pathlib import Path
import shutil
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cut-rank-tree" / "wide-public"))
from bench import build  # noqa: E402

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("destination", type=Path)
parser.add_argument(
    "--core", type=Path, default=HERE.parents[2] / "crates/quantsim_core"
)
args = parser.parse_args()
args.destination.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory() as temp:
    core = Path(temp) / "core"
    core.mkdir()
    for name in ("Cargo.toml", "Cargo.lock", "build.rs"):
        shutil.copyfile(args.core / name, core / name)
    for name in ("src", "examples", "circuits"):
        shutil.copytree(args.core / name, core / name)
    tree = core / "src/core/compact/cut_tree.rs"
    source = tree.read_text()
    build_dir = args.destination / "build"
    for method in ("direct", "values", "shared"):
        code = source
        if method == "direct":
            target = "let contract = if repeated_leaf_pairs("
            assert code.count(target) == 1
            code = code.replace(
                target, "let contract = if false && repeated_leaf_pairs("
            )
        if method == "values":
            code = code.replace(
                "        shared_parities\n", "        value_parities\n", 1
            )
            variant = (HERE.parent / "cut-rank-palette/tree_values.rs").read_text()
            # Archived cores predate the frontier leaf.
            if "Node::Frontier(" not in source:
                variant = "".join(
                    line
                    for line in variant.splitlines(keepends=True)
                    if "Node::Frontier(" not in line
                )
            code += variant
        tree.write_text(code)
        build(core, build_dir)
        shutil.copy2(build_dir / "worker", args.destination / method)
