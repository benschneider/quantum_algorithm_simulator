"""Instrument a disposable copy to attribute duration and visits to each bucket arity."""

import csv
from collections import Counter
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from network_sweep import HERE, graph, points, run


def inject(source, loop, stage):
    assert source.count(loop) == 1
    a = source.index(loop) + len(loop)
    if "b.apply" in source[a : a + 260]:
        b = source.index(";", source.index("b.apply", a)) + 1
    else:
        b = source.index("});", a) + 3
    tail = """let elapsed=clock.elapsed().as_nanos();
            let stats=times.entry(("STAGE",b.inputs)).or_default();
            stats.0+=1; stats.1+=b.states as u128; stats.2+=elapsed;""".replace(
        "STAGE", stage
    )
    return (
        source[:a]
        + "let clock=std::time::Instant::now();"
        + source[a:b]
        + tail
        + source[b:]
    )


def main(tmp):
    # Use the usual worker and library build, changing only the local module.
    core = Path("crates/quantsim_core")
    shutil.copytree(
        run.ROOT / core, tmp / core, ignore=shutil.ignore_patterns("target", ".git")
    )
    run.ROOT = tmp
    path = tmp / core / "src/core/parity_network.rs"
    s = path.read_text()
    pos = s.index("        grad.fill(0.")
    s = (
        s[:pos]
        + "let mut times=std::collections::BTreeMap::<_,(u128,u128,u128)>::new();\n"
        + s[pos:]
    )
    s = inject(s, "for b in &self.buckets {", "forward")
    s = inject(s, "for b in self.buckets.iter().rev() {", "reverse")
    pos = s.index("        Ok(value.re)")
    s = (
        s[:pos]
        + 'for ((name,arity),(calls,states,ns)) in times {eprintln!("{name},{arity},{calls},{states},{ns}");}\n'
        + s[pos:]
    )
    path.write_text(s)
    worker = run.build(tmp, HERE / "network_worker.rs")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("n depth seed phase inputs calls assignments ns".split())
    for n, seed in [(128, 311), (128, 809), (4096, 311)]:
        edges = graph(n, True, seed)
        (tmp / "edges").write_text(
            str(n) + "\n" + "\n".join(f"{a} {b}" for a, b in edges)
        )
        (tmp / "points").write_text(" ".join(map(str, points(4)[0])))
        proc = subprocess.run(
            [worker, tmp / "edges", tmp / "points", "refine"],
            check=True,
            text=True,
            capture_output=True,
            env=dict(os.environ, PARITY_BUFFERS="shared"),
        )
        count, volume, elapsed = Counter(), Counter(), Counter()
        for phase, arity, calls, states, ns in csv.reader(proc.stderr.splitlines()):
            k = (phase, int(arity))
            count[k] += int(calls)
            volume[k] += int(states)
            elapsed[k] += int(ns)
        for k in sorted(count):
            out.writerow([n, 4, seed, *k, count[k], volume[k], elapsed[k]])
        whole = int(float(proc.stdout.splitlines()[2].split()[0]))
        out.writerow([n, 4, seed, "other", 0, 0, 0, whole - sum(elapsed.values())])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as raw:
        main(Path(raw))
