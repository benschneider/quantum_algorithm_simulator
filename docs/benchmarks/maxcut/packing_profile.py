"""Measure elapsed lane and group durations in disposable instrumented workers."""

import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from five_sweep import POINTS, graph, HERE
from network_sweep import run

CORE = HERE.parents[2] / "crates/quantsim_core/src/core"


def worker(tmp, method):
    source = CORE / "parity_network"
    dst = tmp / source.name
    shutil.copytree(source, dst)
    shutil.copy(source.with_suffix(".rs"), tmp)
    shutil.copy(HERE / "neighborhoods.rs", tmp)
    file = dst / "batch.rs"
    if method == "before":
        subprocess.run(
            ["patch", str(file), str(HERE / "packing/baseline.patch")],
            check=True,
            stdout=sys.stderr,
        )
    s = file.read_text()

    def sub(a, b):
        nonlocal s
        assert s.count(a) == 1, a
        s = s.replace(a, b)

    sub("struct Lane<'a> {", "struct Lane<'a> {\n elapsed: u128,")
    sub(
        "for job in &mut self.jobs {",
        "let begin=std::time::Instant::now();for job in &mut self.jobs {",
    )
    sub(
        "        Ok(())\n    }\n}",
        "        self.elapsed=begin.elapsed().as_nanos();Ok(())\n    }\n}",
    )
    sub(
        "for b in &mut self.bands {",
        'eprintln!("begin");for b in &mut self.bands {let start=std::time::Instant::now();',
    )
    if method == "before":
        sub(
            "                continue;",
            "                report(&b.lanes,start);continue;",
        )
        at = "b.lanes[0].run(params, &mut self.arena[..b.stride])?;"
        sub(at, at + "report(&b.lanes,start);")
    else:
        at = "run(b, &mut self.arena, params)?;"
        sub(at, at + "report(b,start);")
    s += """
fn report(lanes:&[Lane],start:std::time::Instant){
    eprintln!("group {}",start.elapsed().as_nanos());
    for l in lanes {
        let work:u64=l.jobs.iter().map(|j|j.plan.input_visits() as u64).sum();
        let size=l.jobs.iter().map(|j|j.plan.arena_bytes()).max().unwrap();
        let area:u128=l.jobs.iter().map(|j|j.plan.arena_bytes() as u128*j.plan.input_visits() as u128).sum();
        eprintln!("{} {} {} {} {}",l.jobs.len(),work,size,area,l.elapsed);
    }
}
"""
    file.write_text(s)
    w = tmp / "w.rs"
    w.write_text(
        "mod parity_network;\n"
        + (HERE / "network_worker.rs").read_text().replace("quantsim_core::core::", "")
    )
    return run.build(
        tmp, w, extra_crates=("rayon", "num_complex"), rustc_args=["--cfg", "batch"]
    )


def profile():
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "method seed group group_ns lane jobs visits bytes byte_visits lane_ns".split()
    )
    os.environ.update(PARITY_BATCH="8,32", RAYON_NUM_THREADS="8")
    for method in ["before", "after"]:
        with tempfile.TemporaryDirectory() as folder:
            tmp = Path(folder)
            exe = worker(tmp, method)
            (tmp / "points").write_text(
                "\n".join(" ".join(map(str, p)) for p in POINTS)
            )
            for seed, cap in [(311, 24), (809, 25), (1259, 28)]:
                os.environ["PARITY_VISITS"] = str(1 << cap)
                (tmp / "edges").write_text(
                    "4096\n" + "".join(f"{a} {b}\n" for a, b in graph(4096, True, seed))
                )
                p = subprocess.run(
                    [exe, tmp / "edges", tmp / "points", "refine"],
                    check=True,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                assert p.stderr.count("begin\n") == 2
                groups = p.stderr.split("begin\n")[-1].split("group ")[1:]
                for b, g in enumerate(groups):
                    ns, *lanes = g.strip().splitlines()
                    assert 1 <= len(lanes) <= 8
                    rows = [list(map(int, line.split())) for line in lanes]
                    assert sum(r[2] for r in rows) <= 32 << 20
                    for j, row in enumerate(rows):
                        out.writerow([method, seed, b, ns, j, *row])


def histogram(rows, seed):
    area = sum(row[0] * row[-1] for row in rows)
    assert all(row[0] > 0 and row[-1] > 0 for row in rows)
    for threshold in (0, 4, 8, 12, 16):
        big = [row for row in rows if row[-1] >= threshold << 20]
        a = sum(row[0] * row[-1] for row in big)
        yield [seed, threshold, len(big), sum(row[0] for row in big), a, a / area]


def sizes(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("seed threshold_MiB jobs visits byte_visits fraction".split())
    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        (tmp / "points").write_text("0 " * 10)
        for seed, cap in [(311, 24), (809, 25), (1259, 28)]:
            (tmp / "edges").write_text(
                "4096\n" + "".join(f"{a} {b}\n" for a, b in graph(4096, True, seed))
            )
            result = subprocess.check_output(
                [exe, tmp / "edges", tmp / "points", "detail"],
                env=dict(os.environ, PARITY_VISITS=str(1 << cap), PARITY_PROFILE="1"),
                text=True,
            )
            rows = [list(map(int, line.split())) for line in result.splitlines()]
            out.writerows(histogram(rows, seed))


if __name__ == "__main__":
    if len(sys.argv) == 1:
        profile()
    else:
        sizes(sys.argv[1])
