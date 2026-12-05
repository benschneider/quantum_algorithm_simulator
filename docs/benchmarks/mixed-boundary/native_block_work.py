"""Audit actual per-merge work in an instrumented copy of the native batch lookup."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from block_trials import addresses
from run import HERE, PROBES, ROOT, fixture
from terminal_trials import SEEDS, write_rows
from thread_scaling import limits


def build_audit(folder, target):
    source = ROOT / "crates/quantsim_core"
    core = folder / "crates/quantsim_core"
    core.mkdir(parents=True)
    shutil.copytree(source / "src", core / "src")
    for name in ("Cargo.toml", "Cargo.lock", "build.rs"):
        shutil.copyfile(source / name, core / name)
    for name in ("circuits", "gates", "examples"):
        (core / name).symlink_to(source / name, target_is_directory=True)
    subprocess.run(["git", "apply", HERE / "native-block-workers/work-counts.patch"],
                   cwd=folder, check=True)
    binaries = core / "src/bin"
    (binaries / "fixture").mkdir(parents=True, exist_ok=True)
    shutil.copyfile(HERE / "native_block_lookup.rs", binaries / "work_counts.rs")
    shutil.copyfile(HERE / "fixture.rs", binaries / "fixture/mod.rs")
    subprocess.run(["cargo", "build", "--release", "--locked", "--offline",
                    "--features", "quadratic-stabilizer-index", "--bin", "work_counts",
                    "--target-dir", target], cwd=core, check=True)
    return target / "release/work_counts"


def main(output, build_cache, counts=(1, 2, 4, 8)):
    rows = []
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)
        binary = build_audit(folder, build_cache or folder / "target")
        queries = folder / "queries"
        queries.write_text("\n".join(map(str, addresses(22, PROBES, "scattered"))))
        for seed in SEEDS:
            gates = folder / "gates"
            gates.write_text("\n".join(fixture(22, seed, "mixed")))
            for workers in counts:
                env = {**os.environ, **limits(workers)}
                run = subprocess.run([binary, "22", gates, queries, folder / "amplitudes"],
                                     capture_output=True, text=True, env=env, check=True)
                assert run.stdout.startswith("Blocks,")
                fields = dict(line.split("=", 1) for line in run.stderr.splitlines())
                computed, hits = (json.loads(fields[key]) for key in ("computed", "hits"))
                work = (computed, hits, fields["macs"], fields["gemm_macs"])
                if workers == 1:
                    reference = work
                assert work == reference, (seed, workers)
                digest = hashlib.sha256(json.dumps([computed, hits]).encode()).hexdigest()
                rows.append((seed, workers, len(computed), sum(computed), sum(hits),
                             fields["macs"], fields["gemm_calls"], fields["gemm_macs"], digest, fields.get("groups", 0), fields.get("lanes", 0)))
    write_rows(output, "seed workers merges contractions cache_hits complex_macs "
                       "gemm_tiles gemm_macs per_merge_sha256 query_groups concurrent_chunks", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "native-block-workers/work-counts.csv")
    parser.add_argument("--build-cache", type=Path, help="optional separate Cargo target directory")
    parser.add_argument("--workers", type=int, nargs="+", default=[1, 2, 4, 8])
    args = parser.parse_args()
    if args.workers[0] != 1 or min(args.workers) < 1:
        parser.error("start the worker sweep with the one-worker reference")
    main(args.output, args.build_cache.resolve() if args.build_cache else None, args.workers)
