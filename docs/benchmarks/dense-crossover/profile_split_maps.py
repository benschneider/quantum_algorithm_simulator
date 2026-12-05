"""Profile consecutive split checks in a temporary copy of split.rs."""

import csv
import hashlib
import itertools
from pathlib import Path
import random
import sys

from profile_tight_transfers import call


def instrument(path):
    live = Path(__file__).resolve().parents[3] / "crates/quantsim_core/src/core/grouped/split.rs"
    if path.samefile(live):
        raise ValueError("use a separate source tree for diagnostic builds")
    text = path.read_text()
    if 'eprintln!("pass,' in text:
        raise ValueError("already instrumented")
    reuse = "maps.0.is_some()" if "fn project_maps(" in text else "false"

    def before(needle, addition):
        nonlocal text
        if text.count(needle) != 1:
            raise ValueError(needle)
        text = text.replace(needle, addition + needle)

    before("        loop {\n            let factor", "        let mut step = 0;\n")
    before("            // A successful split", """            if factor.wires.len() >= 16 {
                eprintln!("pass,{step},{}", factor.wires.len());
            }
            step += 1;
""")
    before("        // Each wire defines", f"""        let known = {reuse};
        let large = values.len() >= 1 << 16;
        let start = std::time::Instant::now();
""")
    before("        let pivot = pivot.unwrap", "        let elapsed = start.elapsed().as_nanos();\n")
    before("        let mut failed_address", """        let report = |bit: isize| {
            if large {
                eprintln!("map,{pivot},{bit},{},{elapsed}", u8::from(known));
            }
        };
""")
    before("            let scale = 1.0_f64.hypot", "            report(bit as isize);\n")
    before("        Ok(None)\n    }\n}\n\n// Insert", "        report(-1);\n")
    path.write_text(text)


def trace(log):
    counts, times, reused, choices = [0, 0], [0, 0], 0, []
    pending = None
    for row in log.splitlines():
        kind, *rest = row.split(",")
        if kind == "pass":
            assert pending is None
            pending = tuple(map(int, rest))
        elif kind == "map":
            step, width = pending
            pending = None
            pivot, bit, known, elapsed = map(int, rest)
            assert step > 0 or known == 0
            reused += known
            counts[step > 0] += 1
            times[step > 0] += elapsed
            choices.append((step, width, pivot, bit))
    assert choices and pending is None
    digest = hashlib.sha256(repr(choices).encode()).hexdigest()
    return (*counts, reused, *times, digest)


def compare(old, new):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["round", "family", "workers", "policy", "build", "initial",
                     "repeat", "reused", "initial_ns", "repeat_ns", "pivot_bit_digest"])
    cases = list(itertools.product(("zero", "plus", "three", "rotated"), (1, 4, 8), ("tight", "fresh")))
    builds = [("base", old), ("final", new)]
    rng = random.Random(311)
    decisions = {}
    for rep in range(6):
        rng.shuffle(cases)
        for kind, threads, policy in cases:
            rng.shuffle(builds)
            for label, worker in builds:
                _, log = call(worker, (22, kind, threads, policy))
                result = trace(log)
                assert result[-1] == decisions.setdefault((kind, policy), result[-1])
                writer.writerow([rep, kind, threads, policy, label, *result])


if __name__ == "__main__":
    if sys.argv[1] == "instrument":
        instrument(Path(sys.argv[2]))
    else:
        compare(*sys.argv[1:])
