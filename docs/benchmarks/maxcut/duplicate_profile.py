"""Count identical ordered contraction expressions in a disposable core build."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import sys
import os

from five_sweep import N, SEED, P
from network_sweep import HERE, run, graph


def main(tmp):
    core = Path("crates/quantsim_core")
    shutil.copytree(
        run.ROOT / core, tmp / core, ignore=shutil.ignore_patterns("target", ".git")
    )
    run.ROOT = tmp
    path = tmp / core / "src/core/parity_network.rs"
    # Inspect the graph before consumer layout. The diagnostic uses the
    # original producer offsets and never evaluates a numeric plan.
    s = path.read_text().replace(
        "plan.layout();",
        """
        let offsets: Vec<_>=plan.leaves.iter().map(|l|l.offset)
            .chain(plan.buckets.iter().map(|b|b.output)).collect();
        for b in &mut plan.buckets {
            for x in &mut b.steps[..b.inputs] { *x=offsets[*x as usize] as u32; }
        }
    """,
    )
    path.write_text(s)
    with path.open("a") as f:
        for name in ("duplicates", "lifetimes"):
            f.write((HERE / f"batch/{name}.rs").read_text())
    shutil.copy(HERE / "neighborhoods.rs", tmp)
    worker = tmp / "network_worker.rs"
    s = (HERE / worker.name).read_text()
    s = (
        s[: s.index("    let plan_ns")]
        + '    if std::env::var("LIFETIMES").is_ok() {quantsim_core::core::parity_network::lifetimes(&plans)}else{quantsim_core::core::parity_network::profile(&plans)}\n}\n'
    )
    worker.write_text(s)
    worker = run.build(tmp, worker)
    (tmp / "graph").write_text(
        f"{N}\n" + "\n".join(f"{i} {j}" for i, j in graph(N, True, SEED))
    )
    (tmp / "point").write_text(" ".join(map(str, P)))
    cmd = [worker, tmp / "graph", tmp / "point", "refine"]
    subprocess.run(cmd, check=True)
    for i, path in enumerate(sys.argv[1:], 1):
        with Path(path).open("w") as f:
            subprocess.run(
                cmd, check=True, stdout=f, env=dict(os.environ, LIFETIMES=str(i))
            )


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as raw:
        main(Path(raw))
