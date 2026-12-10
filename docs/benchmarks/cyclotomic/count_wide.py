"""Wide ladder timings and an independent four-state, 70-decimal reference."""
import argparse
import json
import random
from pathlib import Path
import statistics
import sys
import tempfile

import mpmath as mp

from count_sweep import HERE, ROOT, dense_reference, fixture, requested, timed_worker


def reference(n, words):
    # The first H layer gives equal amplitudes; in each pair gadget T sees the XOR.
    # A rung has four assignments, numbered by the top bit and the bottom bit.
    # Closing the periodic ladder takes the trace of the four-rung-state transfer.
    length = n // 2
    with mp.workdps(70):
        omega = mp.exp(mp.j * mp.pi / 4)
        hop = mp.matrix(4, 4)
        for a in range(4):
            for b in range(4):
                hop[a, b] = omega ** (a ^ b).bit_count()
        transfers = []
        for y in range(4):
            local = [omega ** ((s & 1) ^ (s >> 1)) * (-1) ** (s & y).bit_count() / 4 for s in range(4)]
            transfers.append(mp.diag(local) * hop)
        ans = []
        for word in words:
            row = mp.eye(4)
            for i in range(length):
                y = ((word >> i) & 1) | (2 * ((word >> (length + i)) & 1))
                row = row * transfers[y]
            ans.append(complex(sum(row[k, k] for k in range(4))))
        return ans


def spin_reference(circuit, words):
    """Contract independent Ising edge factors on vertex spins using opt_einsum."""
    import numpy as np
    import opt_einsum as oe

    n = circuit["num_qubits"]
    steps = circuit["steps"]
    h = [{"id": "H", "qubits": [i]} for i in range(n)]
    assert steps[0] == steps[-1] == h
    edges = []
    for i in range(1, len(steps) - 1, 3):
        a, b = steps[i][0]["qubits"]
        assert steps[i] == steps[i+2] == [{"id": "CX", "qubits": [a,b]}]
        assert steps[i+1] == [{"id": "ZPow", "qubits": [b], "params": [0.25]}]
        edges.append((a,b))
    labels = [oe.get_symbol(a) + oe.get_symbol(b) for a,b in edges] + [oe.get_symbol(q) for q in range(n)]
    winner = None
    for seed in range(10):
        order = list(range(len(labels)))
        random.Random(seed).shuffle(order)
        eq = ','.join(labels[i] for i in order) + '->'
        shapes = [tuple(2 for _ in labels[i]) for i in order]
        path, cost = oe.contract_path(eq, *shapes, shapes=True, optimize="greedy")
        if winner is None or cost.opt_cost < winner[0]:
            winner = cost.opt_cost, cost.largest_intermediate, order, eq, shapes, path
    ops, largest, order, eq, shapes, path = winner
    if int(largest) * 16 > 128 << 20 or ops > 100_000_000:
        return {"status": "reference planning limit", "max_entries": int(largest), "operations": int(ops)}
    expr = oe.contract_expression(eq, *shapes, optimize=path)
    w = np.exp(1j * np.pi / 4)
    edge = np.array([[1,w],[w,1]], dtype=np.complex128)
    signs = [np.array([0.5, 0.5]), np.array([0.5, -0.5])]
    out = []
    for word in words:
        operands = [edge] * len(edges) + [signs[(word >> q) & 1] for q in range(n)]
        v = complex(expr(*(operands[i] for i in order)))
        out.append([v.real, v.imag])
    return {"amplitudes": out, "max_entries": int(largest), "operations": int(ops)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--widths", nargs="+", default=[32, 64, 128], type=int)
    p.add_argument("--layout", choices=["ladder", "shuffled"], default="ladder")
    p.add_argument("--trials", default=3, type=int)
    p.add_argument("--public", type=Path, default=ROOT / "target/release/examples/phase_count_lookup")
    p.add_argument("--output", type=Path, required=True)
    o = p.parse_args()
    description = ("70-decimal periodic ladder transfer (4 x 4)" if o.layout == "ladder" else
                   "opt_einsum complex128 sum over spin assignments; 10 deterministic greedy orders")
    report = {"reference": description, "layout": o.layout,
              "limits": {"seconds": 15, "rss_mib": 1024, "rss_watchdog_trigger_mib": 896},
              "dense_checks": {}, "cases": []}
    if min(o.widths) < 8 or max(o.widths) > 128 or any(n % 4 for n in o.widths):
        p.error("choose multiples of 4 between 8 and 128")
    for n in [8, 12, 20]:
        words = requested(n, 311 + n, 16, "mixed")
        circuit = fixture(n, o.layout, 311)
        v = dense_reference(circuit, words)
        check = (reference(n, words) if o.layout == "ladder" else
                 [complex(*a) for a in spin_reference(circuit, words)["amplitudes"]])
        err = max(abs(x-y) for x, y in zip(v, check))
        assert err < 1e-13
        report["dense_checks"][n] = err
    with tempfile.TemporaryDirectory() as temp:
        cpath, wpath = (Path(temp) / f for f in ["circuit.json", "words.json"])
        for n in o.widths:
            words = requested(n, 311 + n, 16, "mixed")
            circ = fixture(n, o.layout, 311)
            cpath.write_text(json.dumps(circ))
            wpath.write_text(json.dumps(words))
            oracle = {}
            if o.layout == "ladder":
                ref = reference(n, words)
            else:
                oracle = timed_worker([sys.executable, __file__, "reference", cpath, wpath],
                                      limit_mib=1024, timeout=15)
                ref = [complex(*a) for a in oracle.pop("amplitudes", [])]
            case = {"width": n, "oracle": oracle, "gates": sum(map(len, circ["steps"])), "words": words,
                    "reference": [[z.real, z.imag] for z in ref], "runs": []}
            report["cases"].append(case)
            declined = set()
            for trial in range(o.trials):
                routes = ["public", "count-quotient", "complex-quotient"]
                for route in (routes if trial % 2 == 0 else reversed(routes)):
                    if route in declined:
                        continue
                    cmd = [o.public] if route == "public" else [sys.executable, HERE / "phase_count.py"]
                    cmd.extend([cpath, wpath])
                    if route != "public":
                        cmd.append("--quotient")
                    if route.startswith("complex"):
                        cmd.append("--complex")
                    result = timed_worker(cmd, limit_mib=1024, timeout=15)
                    result.update(route=route, trial=trial)
                    if "amplitudes" in result:
                        v = [complex(*z) for z in result.pop("amplitudes")]
                        assert len(v) == len(words) and all(abs(z) < 2 for z in v)
                        if ref:
                            assert len(v) == len(ref)
                            result["max_abs_error"] = max(abs(a-b) for a,b in zip(v, ref))
                            result["max_relative_nonzero"] = max(
                                abs((a-b)/b) for a,b,y in zip(v, ref, words)
                                if y.bit_count() % 2 == 0 and abs(b) > 1e-56)
                        else:
                            result["checked"] = "odd outputs only"
                        result["max_odd_residual"] = max(abs(a) for a,y in zip(v, words) if y.bit_count() % 2)
                        if result.get("max_relative_nonzero", 0) > 1e-6 or result["max_odd_residual"] > 1e-13:
                            raise ValueError(result)
                    else:
                        declined.add(route)
                    case["runs"].append(result)
                    o.output.write_text(json.dumps(report, indent=2) + "\n")
            for route in ["public", "count-quotient", "complex-quotient"]:
                runs = [r for r in case["runs"] if r["route"] == route]
                print(n, route, runs[0].get("status", runs[0].get("method")),
                      statistics.median(r.get("seconds", r["wall_seconds"]) for r in runs),
                      max(r["peak_mib"] for r in runs), flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["reference"]:
        c, w = [json.loads(Path(path).read_text()) for path in sys.argv[2:]]
        print(json.dumps(spin_reference(c, w)))
    else:
        main()
