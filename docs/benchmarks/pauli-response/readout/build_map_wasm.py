"""Build the portable timing adapter against the locked core."""

from pathlib import Path
import json
import subprocess
import sys

here = Path(__file__).resolve().parent
core = here.parents[3] / "crates/quantsim_core"
target = "wasm32-unknown-unknown"
artifacts = subprocess.check_output(
    [
        "cargo",
        "build",
        "--manifest-path",
        core / "Cargo.toml",
        "--release",
        "--lib",
        "--target",
        target,
        "--locked",
        "--offline",
        "--message-format=json",
    ],
    text=True,
)
for item in map(json.loads, artifacts.splitlines()):
    if item.get("target", {}).get("name") == "quantsim_core":
        lib = next(Path(f) for f in item["filenames"] if f.endswith(".rlib"))
deps = lib.parent / "deps"
subprocess.run(
    [
        "rustc",
        here / "map_wasm.rs",
        "--edition=2021",
        "--crate-type=cdylib",
        "--target",
        target,
        "-O",
        "-L",
        f"dependency={deps}",
        "-L",
        f"dependency={deps.parents[2] / 'release' / 'deps'}",
        "--extern",
        f"quantsim_core={lib}",
        "-o",
        sys.argv[1],
    ],
    check=True,
)
