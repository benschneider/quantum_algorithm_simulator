"""Execute the same core integration assertions in a WASM module under Node."""

import json
import sys
from pathlib import Path
import subprocess
import tempfile

core = Path(__file__).resolve().parents[3] / "crates/quantsim_core"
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
args = []
for item in map(json.loads, artifacts.splitlines()):
    if item.get("target", {}).get("name") in ("num_complex", "quantsim_core"):
        path = next(Path(f) for f in item["filenames"] if f.endswith(".rlib"))
        args.extend(["--extern", f"{item['target']['name']}={path}"])
        if item["target"]["name"] == "num_complex":
            deps = path.parent
suite = sys.argv[1] if len(sys.argv) > 1 else "parity_network"
assert suite in ("parity_network", "pauli_response", "real_readout", "joint_parity", "linear_parity")
src = (core / "tests" / (suite + ".rs")).read_text()
tests = [part.split("(")[0] for part in src.split("#[test]\nfn ")[1:]]
assert len(tests) >= 3
src = (
    src.replace("#[test]\n", "")
    + '\n#[no_mangle] pub extern "C" fn check() { '
    + "".join(name + "();" for name in tests)
    + " }"
)
with tempfile.TemporaryDirectory() as tmp:
    rs = Path(tmp) / "probe.rs"
    rs.write_text(src)
    wasm = rs.with_suffix(".wasm")
    subprocess.run(
        [
            "rustc",
            rs,
            "--edition=2021",
            "--crate-type=cdylib",
            "--target",
            target,
            "-O",
            "-L",
            f"dependency={deps}",
            "-L",
            f"dependency={deps.parents[2] / 'release' / 'deps'}",
            *args,
            "-o",
            wasm,
        ],
        check=True,
    )
    js = """
const mod = new WebAssembly.Module(require("fs").readFileSync(process.argv[1]));
const imports = {};
for (const {module,name} of WebAssembly.Module.imports(mod))
  (imports[module] ??= {})[name]=()=>{throw Error(name)};
new WebAssembly.Instance(mod,imports).exports.check();
"""
    subprocess.run(["node", "-e", js, wasm], check=True)
print("Portable assertions passed", tests)
