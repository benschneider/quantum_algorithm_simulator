"""Build an untimed diagnostic which stops before the compact fallback."""

from pathlib import Path
import sys
from build_forced import build


def trace(compact):
    p = compact / "monomial/tables/paths/factor.rs"
    s = p.read_text()
    key = "    let mut tables = vec![Table::default()];"
    assert s.count(key) == 1
    p.write_text(
        s.replace(
            key,
            """    eprintln!("layout,{},{},{},{},{}",plan.free.count_ones(),remaining.count_ones(),groups.len(),work,groups.iter().map(|g|g.basis.rows.len()).max().unwrap_or(0));
"""
            + key,
        )
    )
    p = compact / "amplitude.rs"
    s = p.read_text()
    key = "let readout = self.prepare_amplitude_source(remap, plan)?;"
    assert s.count(key) == 1
    p.write_text(
        s.replace(
            key,
            'if self.num_qubits>20 {panic!("diagnostic stopped before fallback");}\n'
            + key,
        )
    )


if __name__ == "__main__":
    build(Path(sys.argv[1]), trace)
