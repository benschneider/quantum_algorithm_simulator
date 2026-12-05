"""Compile the previous order function alongside the current one in a temporary core."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
CORE = HERE.parents[2] / "crates/quantsim_core"


def compare(previous):
    source = previous.read_text()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        shutil.copytree(CORE / "src", root / "src")
        for name in ("Cargo.toml", "Cargo.lock"):
            shutil.copy(CORE / name, root / name)
        for name in ("examples", "circuits"):
            (root / name).symlink_to(CORE / name, target_is_directory=True)
        plan = root / "src/core/compact/blocks/plan.rs"
        checks = (HERE / "check_order_equivalence.rs").read_text().split("\n", 1)[1]
        if "struct Network" in source:
            # The endpoint-based planner has the same tensor and priority types.
            # Import its original address counter independently for comparison.
            types = source[
                source.index("struct Projections") : source.index("// Every live axis")
            ]
            body = source[
                source.index("fn order(") : source.index("pub(super) enum Decline")
            ]
            body = body[: body.rindex("}") + 1] + "\n"
            checks = checks.replace(
                "legacy::order(&leaves, count, seed, p, &mut old)",
                "legacy::order(&network, count, seed, p, &mut old, f64::MAX)",
            )
            checks = (
                checks.replace(
                    "Priority::WorkPerInput,",
                    "Priority::WorkPerInput, Priority::RelativeGrowth,",
                )
                .replace("0..96", "0..128")
                .replace("attempt % 3", "attempt % 4")
                .replace("attempt / 3", "attempt / 4")
            )
            preamble = "use super::*;\nuse std::collections::HashSet;\n"
        else:
            # The first planner used a different tensor and queue layout.
            preamble = "use super::*;\nuse std::collections::{BTreeSet,HashSet};\n"
            types = source[source.index("struct Tensor") : source.index("type Pair")]
            types += source[
                source.index("type Pair") : source.index(
                    "#[derive(Clone, Copy)]\nenum Priority"
                )
            ]
            body = source[
                source.index("fn candidate(") : source.index("pub(super) fn select(")
            ]
            if "RelativeGrowth" in plan.read_text():
                body = body.replace(
                    "match priority {",
                    "match priority { Priority::RelativeGrowth => unreachable!(),",
                )
        types = (
            types.replace("struct Projections", "pub(super) struct Projections")
            .replace("    fn new(addresses:", "    pub(super) fn new(addresses:")
            .replace("\n    counts:", "\n    pub(super) counts:")
            .replace("\n    remaining_probes:", "\n    pub(super) remaining_probes:")
        )
        (plan.with_suffix("") / "legacy.rs").write_text(
            preamble + types + body.replace("fn order(", "pub(super) fn order(")
        )
        with plan.open("a") as f:
            f.write(checks)
        subprocess.run(
            [
                "cargo",
                "test",
                "--release",
                "--locked",
                "--offline",
                "--lib",
                "--manifest-path",
                root / "Cargo.toml",
                "--target-dir",
                CORE / "target",
                "deterministic_order_matches_legacy",
                "--",
                "--nocapture",
            ],
            check=True,
        )


if __name__ == "__main__":
    compare(Path(sys.argv[1]))
