"""Build identical black-box probes against the recorded baseline or a working tree."""

import argparse
import json
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = "c61d834"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("revision", choices=["baseline", "updated"])
    parser.add_argument("kind", choices=["core", "editor"])
    parser.add_argument(
        "out", type=Path, help="scratch directory for source, artifacts and binaries"
    )
    parser.add_argument(
        "--target-dir", type=Path, help="reuse a native release dependency cache"
    )
    parser.add_argument(
        "--source-root", type=Path, help="build the updated API against a saved checkout"
    )
    args = parser.parse_args()
    if args.source_root and args.revision != "updated":
        parser.error("--source-root requires the updated API")
    out = args.out.resolve()
    out.mkdir(exist_ok=True, parents=True)
    source = args.source_root.resolve() if args.source_root else ROOT
    if args.revision == "baseline":
        source = out / "source-c61d834"
        if not source.exists():
            source.mkdir()
            archive = out / "source.tar"
            subprocess.run(
                [
                    "git",
                    "-C",
                    ROOT,
                    "archive",
                    "-o",
                    archive,
                    BASE,
                    "Cargo.toml",
                    "Cargo.lock",
                    "crates/quantsim_core",
                    "crates/quantsim_ui",
                ],
                check=True,
            )
            subprocess.run(["tar", "-xf", archive, "-C", source], check=True)
            archive.unlink()
            # Expose the original private estimator only to the measurement binary.
            app = source / "crates/quantsim_ui/src/state/app_state.rs"
            with app.open("a") as f:
                f.write(
                    "\nimpl AppState { pub fn estimated_run_buffer_bytes(&self) -> Option<u64> {"
                    "super::memory_estimate::estimated_peak_bytes(self) } }\n"
                )
    target = (args.target_dir or out / ("target-" + args.revision)).resolve()
    deps = target / "release/deps"
    if args.kind == "editor":
        manifest = source / "Cargo.toml"
        flags = ["-p", "quantsim_ui"]
    else:
        manifest = source / "crates/quantsim_core/Cargo.toml"
        flags = ["--features", "quadratic-stabilizer-index"]
    proc = subprocess.run(
        [
            "cargo",
            "build",
            "--release",
            "--locked",
            "--offline",
            "--lib",
            "--manifest-path",
            manifest,
            "--target-dir",
            target,
            "--message-format=json-render-diagnostics",
            *flags,
        ],
        stdout=subprocess.PIPE,
        text=True,
        check=True,
    )
    libraries = {}
    native_paths = []
    for line in proc.stdout.splitlines():
        record = json.loads(line)
        if record["reason"] == "compiler-artifact":
            name = record["target"]["name"]
            if name in {"quantsim_core", "quantsim_ui"}:
                libraries[name] = next(
                    p for p in record["filenames"] if p.endswith(".rlib")
                )
        if record["reason"] == "build-script-executed":
            for path in record["linked_paths"]:
                native_paths.extend(["-L", path])
    extern = [
        arg
        for name, path in libraries.items()
        for arg in ("--extern", f"{name}={path}")
    ]
    cfg = ["--cfg", 'feature="updated"'] if args.revision == "updated" else []
    entry = "editor.rs" if args.kind == "editor" else "probe.rs"
    binary = out / (args.revision + "-" + args.kind)
    subprocess.run(
        [
            "rustc",
            "--edition",
            "2021",
            "-O",
            HERE / entry,
            "-L",
            f"dependency={deps}",
            *native_paths,
            *extern,
            *cfg,
            "-o",
            binary,
        ],
        check=True,
    )
    print(binary)


if __name__ == "__main__":
    main()
