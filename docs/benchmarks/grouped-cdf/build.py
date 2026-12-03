"""Build release workers using independent core source paths. Run from repository root."""
import argparse
from pathlib import Path
import shutil
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("label", choices=["before", "after"])
parser.add_argument("core", type=Path)
args = parser.parse_args()
here = Path(__file__).resolve().parent
root = here.parents[2]
scratch = root / "target/grouped-cdf-bench"
project = scratch / f"worker-{args.label}"
project.mkdir(parents=True, exist_ok=True)
name = f"cdf-bench-{args.label}"
manifest = project / "Cargo.toml"
manifest.write_text(
    f'[workspace]\n[package]\nname="{name}"\nversion="0.1.0"\nedition="2021"\n'
    f'[dependencies]\nquantsim_core={{path="{args.core.resolve()}"}}\nlibc="0.2"\n'
    f'[features]\nmeter=[]\n[[bin]]\nname="{name}"\npath="{here / "worker.rs"}"\n'
)
shutil.copyfile(args.core / "Cargo.lock", project / "Cargo.lock")
target = root / "target/audit"
for metered in (False, True):
    command = ["cargo", "build", "--release", "--offline", "--manifest-path", manifest, "--target-dir", target]
    if metered:
        command += ["--features", "meter"]
    subprocess.run(command, check=True)
    shutil.copy2(target / "release" / name, scratch / (args.label + ("-meter" if metered else "")))
