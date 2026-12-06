"""Rebuild the independent-scan baseline in a temporary source tree."""

from pathlib import Path
import shutil
import sys
import tempfile

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import echo  # noqa: E402

before = """        let partition=ParityPartition::new(width,params,gates,parities,rate>0. && rate<1.)?;
        if partition.moments().ok_or(LIMIT)?>max_moments{return Err("joint parity moment budget exhausted");}
        let mut tables=Vec::new();
        for group in partition.groups(){
            let mut t=Vec::new();
            for k in 1..(1usize<<group.len()){
                let mut wires=std::collections::BTreeSet::new();
                for (j,&r) in group.iter().enumerate(){
                    if k>>j&1!=0 {for &w in &parities[r]{if !wires.insert(w){wires.remove(&w);}}}
                }
                let observable:Vec<_>=wires.into_iter().map(|w|(w,super::super::Pauli::Z)).collect();
                let r=ResponsePlan::new(width,params,gates,&observable)?;
                t.push((r,(1.-2.*rate).powi(observable.len() as i32)));
            }
            tables.push(t);
        }
"""
dest = Path(sys.argv[1]).resolve()
dest.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory() as d:
    rel = Path("crates/quantsim_core")
    src = echo.run.ROOT / rel
    target = Path(d) / rel
    shutil.copytree(src, target, ignore=shutil.ignore_patterns("target"))
    path = target / "src/core/pauli_response/readout/partition.rs"
    s = path.read_text()
    a = s.index("        let f = Frame::parities", s.index("impl JointParityPlan"))
    b = s.index("        Ok(Self {", a)
    path.write_text(s[:a] + before + s[b:])
    echo.run.ROOT = Path(d)
    echo.run.build(dest, here / "worker.rs")
