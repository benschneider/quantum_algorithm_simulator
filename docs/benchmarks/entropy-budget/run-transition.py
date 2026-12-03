"""Matched macOS benchmark. Build selector controls in a disposable source copy."""
import csv
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
TARGET = ROOT / "target" / "star-transition"
ENV = dict(os.environ, RAYON_NUM_THREADS="1")


def build(bench):
    subprocess.run(["cargo", "build", "--locked", "--offline", "--release", "--manifest-path",
                    bench / "Cargo.toml", "--target-dir", TARGET], check=True)
    return str(TARGET / "release/entropy-budget")


def run(exe, edges, mask, label):
    args = [exe, "star-hh", str(edges), str(100 + edges), mask, "5000000000", "transition"]
    with tempfile.TemporaryFile(mode="w+") as log:
        pid = os.posix_spawn(exe, args, dict(ENV, QS_STAR_METHOD=label), file_actions=[(os.POSIX_SPAWN_DUP2, log.fileno(), 1)])
        _, status, usage = os.wait4(pid, 0)
        if status:
            raise RuntimeError((args[:4], status))
        log.seek(0)
        rows = list(csv.reader(log))
    assert len(rows) == 5
    return usage.ru_maxrss, rows


with tempfile.TemporaryDirectory() as scratch:
    source = ROOT / "crates/quantsim_core"
    core = Path(scratch) / "crates/quantsim_core"
    bench = Path(scratch) / "docs/benchmarks/entropy-budget"
    core.mkdir(parents=True)
    bench.mkdir(parents=True)
    for name in ("Cargo.toml", "build.rs", "circuits", "examples"):
        (core / name).symlink_to(source / name)
    shutil.copytree(source / "src", core / "src")
    shutil.copytree(HERE / "src", bench / "src")
    for name in ("Cargo.toml", "Cargo.lock"):
        (bench / name).symlink_to(HERE / name)
    # This worker only runs the bounded transition case. Use the ordinary
    # system allocator without the entropy harness's per-allocation atomics.
    heap = bench.parent / "gate-dominance/src/heap.rs"
    heap.parent.mkdir(parents=True)
    heap.write_text("pub fn start() -> usize { 0 }\npub fn peak() -> usize { 0 }\n")
    # The temporary benchmark copy exposes the thresholds in one executable.
    # Preserve all production eligibility checks and the normal auto decision.
    selector = core / "src/core/grouped/phase_prefix.rs"
    code = selector.read_text()
    start = "let n = self.num_qubits;"
    assert code.count(start) == 1 and code.count("MIN_WIRES") == 4
    code = code.replace(start, start + """
        static METHOD: std::sync::OnceLock<(usize, bool)> = std::sync::OnceLock::new();
        let &(minimum_wires, force_dense) = METHOD.get_or_init(|| match std::env::var("QS_STAR_METHOD").unwrap().as_str() {
            "compact" => (2, false), "dense" => (MIN_WIRES, true), "auto" => (MIN_WIRES, false),
            _ => panic!("unknown benchmark method"),
        });""")
    for old, new in [("n < MIN_WIRES", "n < minimum_wires"),
                     ("nth(MIN_WIRES - 2)", "nth(minimum_wires - 2)"),
                     ("            MIN_WIRES\n", "            minimum_wires\n"),
                     ("if width < minimum ||", "if force_dense || width < minimum ||")]:
        assert code.count(old) == 1
        code = code.replace(old, new)
    selector.write_text(code)
    exe = build(bench)

with (HERE.parent / "cz-tableau-graphs.csv").open() as f:
    masks = [r["mask_hex_lsb_first"] for r in csv.DictReader(f)]
pairs = [(edges, i) for edges in range(4, 21) for i in range(len(masks))]
rng = random.Random(20261202)
rng.shuffle(pairs)
with (HERE / "transition-trials.csv").open("w") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(["edges", "mask", "selector", "peak_rss_bytes", "rep", "compact", "build_ns",
                  "lookup_256_ns", "first_256_shots_ns", "repeat_256_shots_ns", "shot_diffs", "scaled_error"])
    for edges, i in pairs:
        methods = ["auto", "dense" if edges >= 16 else "compact"]
        rng.shuffle(methods)
        for label in methods:
            rss, rows = run(exe, edges, masks[i], label)
            for row in rows:
                assert (row[1] == "true") == (label == "compact" or (label == "auto" and edges >= 16))
                out.writerow([edges, i, label, rss, *row])
        f.flush()
