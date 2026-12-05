"""Measure exclusive MPS stages in a disposable copy of the current source."""

from collections import Counter
import csv
import hashlib
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile

from pressure_gradients import fixture, points_file, write_fixture
from deep_chain_bench import HERE, ROOT, run


def inject(source, old, extra):
    assert source.count(old) == 1, old
    return source.replace(old, old + "\n" + extra)


def main(work):
    core = Path("crates/quantsim_core")
    shutil.copytree(
        ROOT / core, work / core, ignore=shutil.ignore_patterns("target", ".git")
    )
    run.ROOT = work
    chain = work / core / "examples/sycamore_mps/chain.rs"
    s = chain.read_text()
    s += """
struct Scope(&'static str, std::time::Instant);
impl Drop for Scope {
    fn drop(&mut self) { eprintln!("{} {}", self.0, self.1.elapsed().as_nanos()); }
}
"""
    start = "let timer = std::time::Instant::now();"

    def end(name):
        return 'eprintln!("' + name + ' {}", timer.elapsed().as_nanos());'

    s = inject(
        s,
        "pub(super) fn move_center(&mut self, target: usize) {",
        'let _scope = Scope("move-center",std::time::Instant::now());',
    )
    s = inject(s, "let width = packed.nrows().min(packed.ncols());", start)
    s = inject(
        s,
        "let (rank, discarded) = roundoff_rank(&r, cutoff_dimension)?;",
        end("pivoted-factor") + start,
    )
    s = inject(s, "form_q(0, q.as_mut_slice());\n    }", end("form-q"))
    op = "let (basis, factor) = projected.qr().unpack();"
    s = inject(s, op, end("sector-qr")).replace(op, start + op)
    chain.write_text(s)
    driver = work / "probe.rs"
    text = (HERE / "mixed_gradient_worker.rs").read_text()
    text = inject(
        text,
        "std::hint::black_box(plan.evaluate(&points[0]).unwrap());",
        'eprintln!("START");',
    )
    driver.write_text(text)
    worker = run.build(
        work, driver, ("num_complex", "nalgebra"), rustc_args=["--cfg", "current"]
    )
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("case workers bindings stage calls ns digest".split())
    for ladder, depth in [(False, 8), (True, 6)]:
        f = fixture(128, depth, ladder)
        g, a = work / "gates", work / "angles"
        write_fixture(f, g)
        points_file(a, f.points)
        for w in (1, 4):
            p = subprocess.run(
                [worker, "reused", g, a],
                env=dict(os.environ, RAYON_NUM_THREADS=str(w)),
                capture_output=True,
                text=True,
                check=True,
            )
            count, total = Counter(), Counter()
            for line in p.stderr.split("START\n")[1].splitlines():
                name, ns = line.split()
                count[name] += 1
                total[name] += int(ns)
            wall, *rows = p.stdout.splitlines()
            data = [float(x) for row in rows for x in row.split()]
            digest = hashlib.sha256(struct.pack(f"<{len(data)}d", *data)).hexdigest()
            total["other"] = int(wall) - sum(total.values())
            assert total["other"] >= 0
            for name, ns in total.items():
                out.writerow([f.name, w, len(rows), name, count[name], ns, digest])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        main(Path(d))
