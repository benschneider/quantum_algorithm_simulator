"""Build the phase-capacity worker in an isolated source copy to compare key widths."""
import argparse
from pathlib import Path
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("key", choices=["native", "u32"])
args = parser.parse_args()
target = ROOT / "target/phase-edge-probes"
source = ROOT / "crates/quantsim_core"

with tempfile.TemporaryDirectory() as tmp:
    core = Path(tmp) / "crates/quantsim_core"
    bench = Path(tmp) / "docs/benchmarks/entropy-budget"
    core.mkdir(parents=True)
    for name in ["Cargo.toml", "build.rs", "circuits", "examples"]:
        (core / name).symlink_to(source / name)
    shutil.copytree(source / "src", core / "src")
    if args.key == "u32":
        path = core / "src/core/grouped/phase_prefix.rs"
        code = path.read_text()
        for old, new in [
            ("weights.entry((a, b))", "weights.entry((a as u32, b as u32))"),
            ("(local[a].unwrap(), local[b].unwrap(), w)",
             "(local[a as usize].unwrap(), local[b as usize].unwrap(), w)"),
        ]:
            assert code.count(old) == 1
            code = code.replace(old, new)
        path.write_text(code)

    bench.mkdir(parents=True)
    for name in ["Cargo.toml", "Cargo.lock", "src"]:
        (bench / name).symlink_to(HERE / name)
    (bench.parent / "gate-dominance").symlink_to(HERE.parent / "gate-dominance")
    (bench / "examples").mkdir()
    # Both probes export identical evidence after evolution. Use fresh files
    # per trial to allow a byte comparison of all shots and normal-range amplitudes.
    worker = (HERE / "examples/phase_capacity.rs").read_text()
    start = "    if n <= 2000 {"
    assert worker.count(start) == 1
    worker = worker.replace(start, """
    use std::io::Write;
    let mut evidence = std::io::BufWriter::new(File::create(std::env::var_os("QS_EDGE_READOUT").unwrap()).unwrap());
""" + start)
    amplitude = "            assert!((actual - expected)"
    assert worker.count(amplitude) == 1
    worker = worker.replace(amplitude, """            evidence.write_all(&actual.re.to_le_bytes()).unwrap();
            evidence.write_all(&actual.im.to_le_bytes()).unwrap();
""" + amplitude)
    start = "    for shot in &shots {"
    assert worker.count(start) == 1
    worker = worker.replace(start, start + """
        let mut encoded = shot.to_bytes_le();
        encoded.resize(n.div_ceil(8), 0);
        evidence.write_all(&encoded).unwrap();
""")
    (bench / "examples/phase_capacity.rs").write_text(worker)
    subprocess.run(["cargo", "build", "--locked", "--offline", "--release",
                    "--manifest-path", bench/"Cargo.toml", "--target-dir", target,
                    "--example", "phase_capacity"], check=True)
    shutil.copy2(target/"release/examples/phase_capacity", target/args.key)
