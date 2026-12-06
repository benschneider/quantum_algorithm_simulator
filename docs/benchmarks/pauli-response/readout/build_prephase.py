"""Rebuild earlier residual compilers for the uniform quotient."""

from pathlib import Path
import shutil
import sys
import tempfile

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import echo  # noqa: E402

old = """    fn residual(f:Frame,width:usize,params:usize,gates:&[Gate],rows:&[Vec<usize>],budget:usize)->Result<(JointParityPlan,OutputMap)>{
        let n=rows.len();
        if let Some(pair)=Self::diagonal(f,params,n,budget)?{return Ok(pair)}
        let plan=JointParityPlan::new(width,params,gates,rows,0.,budget)?;
        let basis=plan.partition().groups().iter().map(|g|g.iter().map(|&i|{
            let mut m=vec![0;n.div_ceil(64)];m[i/64]=1<<(i%64);m
        }).collect()).collect();
        Ok((plan,OutputMap{offset:vec![0;n.div_ceil(64)],basis}))
    }
"""
dest = Path(sys.argv[1]).resolve()
dest.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory() as d:
    rel = Path("crates/quantsim_core")
    target = Path(d) / rel
    shutil.copytree(
        echo.run.ROOT / rel, target, ignore=shutil.ignore_patterns("target")
    )
    if sys.argv[2:] == ["prerank"]:
        f = target / "src/core/pauli_response/readout/sampling/output.rs"
        s = f.read_text()
        start = s.index("        match self.words()", s.index("fn output_cost"))
        end = s.index("        let p = self.output_plan", start)
        f.write_text(s[:start] + s[end:])
    elif sys.argv[2:] == ["prelocal"]:
        f = target / "src/core/pauli_response/readout/linear/phase.rs"
        text = f.read_text()
        a = text.index("    // Partial requests")
        b = text.index("    for ids in blocks.values()", a)
        f.write_text(text[:a] + text[b:])
    else:
        f = target / "src/core/pauli_response/readout/linear/uniform.rs"
        s = f.read_text()
        s = (
            s[: s.index("    fn residual(")]
            + old
            + s[s.index("    /// Number of independent") :]
        )
        for n, rows in [("n", "parities"), ("rows.len()", "&rows")]:
            a = f"Self::residual(f, params, {n}, max_moments)"
            assert s.count(a) == 1
            s = s.replace(a, f"Self::residual(f,width,params,gates,{rows},max_moments)")
        f.write_text(s)
    echo.run.ROOT = Path(d)
    echo.run.build(dest, here / "worker.rs")
