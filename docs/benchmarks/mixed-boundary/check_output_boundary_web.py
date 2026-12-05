"""Build a shuffled lookup for wasm32, run it in Node and check Qulacs."""

from pathlib import Path
import os
import subprocess
import sys
import tempfile

import numpy as np
from run import HERE, ROOT
from block_trials import addresses
from random_block_scaling import random_gates

ADAPTER = """
use quantsim_core::{BasisIndex, circuit::Circuit, types::{Operation,Gate}};
thread_local!{ static OUT:std::cell::RefCell<Vec<u8>>=const{std::cell::RefCell::new(Vec::new())};}
#[no_mangle]
pub fn run(shift:f32)->usize {
 let mut c=Circuit::new(22);
 for line in include_str!("gates").lines(){
  let f:Vec<_>=line.split_whitespace().collect();
  let q=f[1].parse().unwrap();
  let (gate,w,mut p)=match f[0]{
   "H"=>(Gate::H,vec![q],vec![]),
   "T"=>(Gate::ZPow,vec![q],vec![0.25]),
   "Ry"=>(Gate::Ry,vec![q],vec![f[2].parse().unwrap()]),
   "Rz"=>(Gate::Rz,vec![q],vec![f[2].parse().unwrap()]),
   "CX"=>(Gate::CX,vec![q,f[2].parse().unwrap()],vec![]),
   _=>unreachable!(),
  };
  if shift!=0.0 && gate==Gate::Ry {p[0]+=shift;}
  c.steps.push(vec![Operation::new(gate,w,p)]);
 }
 let q:Vec<_>=include_str!("q").lines().map(|s|BasisIndex::from(s.parse::<usize>().unwrap())).collect();
 let b=c.amplitudes_prefix(c.steps.len(),&q).unwrap();
 assert_eq!(format!("{:?}",b.method()),"Blocks");
 assert_eq!(b.amplitudes().len(),256);
 OUT.with(|data|{
  let mut v=data.borrow_mut(); v.clear();
  for z in b.amplitudes(){v.extend(z.re.to_le_bytes());v.extend(z.im.to_le_bytes());}
  v.as_ptr() as usize
 })
}
"""
JS = """
const fs=require("node:fs");
const mod=new WebAssembly.Module(fs.readFileSync(process.argv[1]));
const imports={};
for(const {module,name} of WebAssembly.Module.imports(mod)){
 (imports[module]??={})[name]=()=>{throw Error(name)};
}
const e=new WebAssembly.Instance(mod,imports).exports;
function run(engine,shift) {
 const p=engine.run(shift);
 return Buffer.from(new Uint8Array(engine.memory.buffer,p,4096));
}
const first=run(e,0);
if (!first.equals(run(e,0))) throw Error("repeat changed");
const changed=run(e,0.125);
const fresh=new WebAssembly.Instance(mod,imports).exports;
if (!changed.equals(run(fresh,0.125)) || changed.equals(first)) throw Error("incorrect update");
if (!first.equals(run(e,0))) throw Error("restore failed");
process.stdout.write(first);
"""


def run(tmp, seed):
    core = ROOT / "crates/quantsim_core"
    target = "wasm32-unknown-unknown"
    lib = core / "target" / target / "release"
    gates, q, tmpref, rs, wasm = [
        tmp / p for p in ("gates", "q", "oracle", "adapter.rs", "module.wasm")
    ]
    gates.write_text("\n".join(random_gates("shuffled", seed)))
    q.write_text("\n".join(map(str, addresses(22, 256, "scattered"))))
    rs.write_text(ADAPTER)
    subprocess.run(
        [
            "cargo",
            "build",
            "--manifest-path",
            core / "Cargo.toml",
            "--target",
            target,
            "--target-dir",
            core / "target",
            "--lib",
            "--release",
            "--locked",
            "--offline",
        ],
        check=True,
    )
    subprocess.run(
        [
            "rustc",
            "--edition=2021",
            "--crate-type",
            "cdylib",
            "--target",
            target,
            rs,
            "-o",
            wasm,
            "-C",
            "opt-level=3",
            "-L",
            f"dependency={lib}/deps",
            "-L",
            f"dependency={core}/target/release/deps",
            "--extern",
            f"quantsim_core={lib}/libquantsim_core.rlib",
        ],
        check=True,
    )
    result = np.frombuffer(subprocess.check_output(["node", "-e", JS, wasm]), "<c16")
    subprocess.run(
        [sys.executable, HERE / "run.py", "worker", "22", gates, q, tmpref],
        env=dict(os.environ, OMP_NUM_THREADS="1"),
        check=True,
    )
    reference = np.fromfile(tmpref, "<c16")
    assert result.shape == reference.shape == (256,)
    err = np.max(abs(result - reference))
    assert err < 1e-12
    print(f"Blocks,256,{err:.3e}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        run(Path(directory), int(sys.argv[1]) if len(sys.argv) > 1 else 701)
