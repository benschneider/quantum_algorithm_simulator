"""Build a snapshot or replay matched grouped lookup benchmarks on macOS."""
import argparse
import csv
import math
import filecmp
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import struct

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TARGET = ROOT / "target/grouped-lookup"

parser = argparse.ArgumentParser(description=__doc__)
sub = parser.add_subparsers(dest="action", required=True)
b = sub.add_parser("build")
b.add_argument("core", type=Path)
b.add_argument("executable", type=Path)
b.add_argument("--allow-small-phase", action="store_true", help="lower only the phase-factor width threshold in the temporary core copy")
r = sub.add_parser("run")
r.add_argument("before", type=Path)
r.add_argument("after", type=Path)
r.add_argument("output", type=Path)
x = sub.add_parser("crossover")
x.add_argument("production", type=Path)
x.add_argument("small_phase", type=Path)
x.add_argument("output", type=Path)
args = parser.parse_args()

def build(core, executable, allow_small_phase):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "src").mkdir()
        if allow_small_phase:
            copied = work / "core"
            copied.mkdir()
            for path in ("Cargo.toml", "build.rs", "circuits", "examples"):
                (copied / path).symlink_to((core / path).resolve())
            shutil.copytree(core / "src", copied / "src")
            selector = copied / "src/core/grouped/phase_prefix.rs"
            source = selector.read_text()
            minimum = "const MIN_WIRES: usize = 17;"
            assert source.count(minimum) == 1
            selector.write_text(source.replace(minimum, "const MIN_WIRES: usize = 2;"))
            core = copied
        # The private bench manifest supplies the same locked dependencies as the entropy suite.
        manifest = (HERE / "Cargo.toml").read_text().replace("../../../crates/quantsim_core", str(core.resolve()))
        (work / "Cargo.toml").write_text(manifest)
        shutil.copyfile(HERE / "Cargo.lock", work / "Cargo.lock")
        shutil.copyfile(HERE / "grouped-lookup.rs", work / "src/main.rs")
        subprocess.run(["cargo", "build", "--release", "--locked", "--offline", "--manifest-path",
                        work / "Cargo.toml", "--target-dir", TARGET], check=True)
        executable.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(TARGET / "release/entropy-budget", executable)

def run(binary, case, evidence):
    shape, n, edges, method, seed = case
    exe = str(binary.resolve())
    args = list(map(str, (exe, shape, n, edges, method, seed, evidence)))
    with tempfile.TemporaryFile(mode="w+") as log:
        pid = os.posix_spawn(exe, args, dict(os.environ, RAYON_NUM_THREADS="1"),
                             file_actions=[(os.POSIX_SPAWN_DUP2, log.fileno(), 1)])
        _,status,usage = os.wait4(pid, 0)
        if status:
            raise RuntimeError((args, status))
        log.seek(0)
        return [*log.read().strip().split(","), usage.ru_maxrss]

if args.action == "build":
    build(args.core, args.executable, args.allow_small_phase)
else:
    points = []
    for n in [20,100,5000,10000,20000]:
        points.extend((shape,n,edges,"grouped") for shape,edges in
                      [("local",0), ("star",12), ("chain",12), ("pairs",n//2), ("split-pairs",n//2)])
    for n in [20,100,20000]:
        points.extend(("star",n,e,"auto") for e in [4,11,12,15,16])
    crossover = args.action == "crossover"
    if crossover:
        points = [("star",n,e,"auto") for n in [20,100,20000] for e in [4,8,10,11,12,13,14,15]]
    cases = [(*p,seed) for p in points for seed in (21,53,89)]
    rng = random.Random(1202)
    rng.shuffle(cases)
    with tempfile.TemporaryDirectory() as tmp, args.output.open("w") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(["shape","qubits","edges","method","seed","build","evolution_ns",
                    "lookup_256_ns","sample_256_ns","slots","group_width","nonzero_probes","peak_rss_bytes"])
        for case in cases:
            methods = ([("dense",args.production),("phase",args.small_phase)] if crossover else
                       [("before",args.before),("after",args.after)])
            rng.shuffle(methods)
            pending = []
            for label,exe in methods:
                pending.append([*case,label,*run(exe,case,Path(tmp)/label)])
            if crossover:
                n, edges = case[1:3]
                compact_slots = 2*(n-edges-1)
                for row in pending:
                    assert (int(row[9]) == compact_slots) == (row[5] == "phase"), row
                dense, phase = [(Path(tmp)/label).read_bytes() for label in ("dense","phase")]
                end = 4096 + 256*((n+7)//8)
                assert dense[4096:end] == phase[4096:end], case
                for (dr,di),(pr,pi) in zip(struct.iter_unpack("<dd",dense[:4096]),
                                           struct.iter_unpack("<dd",phase[:4096])):
                    if n <= 100:
                        assert math.hypot(dr-pr,di-pi) * 2**(n/2) < 1e-10, case
                    else:
                        assert (dr,di)==(pr,pi)==(0,0), case
            else:
                assert filecmp.cmp(Path(tmp)/"before",Path(tmp)/"after",shallow=False), case
                assert pending[0][9:12] == pending[1][9:12], case
            w.writerows(pending)
            f.flush()
