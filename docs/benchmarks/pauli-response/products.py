"""Matched Pauli expectation + all gradients with new parameter bindings."""

import csv
from pathlib import Path
import sys
import tempfile
from time import perf_counter_ns as clock


def qulacs(gates, points):
    import qulacs as q

    lines = Path(gates).read_text().splitlines()
    bindings = [
        list(map(float, line.split())) for line in Path(points).read_text().splitlines()
    ]
    n = int(lines[0])
    assert lines[1] == "Z0"
    instructions = [line.split() for line in lines[2:]]
    start = clock()
    circuit = q.ParametricQuantumCircuit(n)
    observable = q.Observable(n)
    observable.add_operator(1.0, "Z 0")
    params = []
    for kind, i, *args in instructions:
        i = int(i)
        if kind == "R":
            k, *axes = args
            circuit.add_parametric_multi_Pauli_rotation_gate(
                [int(a[1:]) for a in axes], ["IXYZ".index(a[0]) for a in axes], 0.0
            )
            params.append((i, -float(k)))
        elif kind == "C":
            circuit.add_CNOT_gate(i, int(args[0]))
        else:
            {
                "S": circuit.add_S_gate,
                "D": circuit.add_Sdag_gate,
                "H": circuit.add_H_gate,
            }[kind](i)
    state = q.QuantumState(n)
    build = clock() - start
    rows = []
    for p in bindings:
        t = clock()
        for j, (i, k) in enumerate(params):
            circuit.set_parameter(j, k * p[i])
        state.set_zero_state()
        circuit.update_quantum_state(state)
        val = observable.get_expectation_value(state)
        g = [0.0] * len(p)
        for (i, k), x in zip(params, circuit.backprop(observable), strict=True):
            g[i] += k * x
        rows.append((clock() - t, val, *g))
    print(clock() - start)
    print(len(instructions), len(params), 0, 0, 0, 1, 0, 0, build)
    for row in rows:
        print(*row)


def run(py, workers, d):
    from hermitian import mixed, np, dense, tape

    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "n rotations seed params method trial accepted nodes build_ms reuse_us batch_ms rss_MiB value_error gradient_error".split()
    )
    fixtures = [
        (8, 34, 23011),
        (10, 34, 23013),
        (12, 34, 23017),
        (14, 34, 23021),
        (7, 42, 23023),
        (8, 46, 23029),
    ]
    qcmd = [py, __file__, "qulacs"]
    cmds = [("qulacs", qcmd)] + [(Path(w).parent.name, [w]) for w in workers]
    for n, count, seed in fixtures:
        for independent in (False, True):
            lines = mixed(n, count, seed).splitlines()
            j = 0
            if independent:
                for k, line in enumerate(lines):
                    if line.startswith("R "):
                        lines[k] = f"R {j} " + line.split(" ", 2)[-1]
                        j += 1
            params = count if independent else 4
            points = np.random.default_rng(seed).uniform(-1.6, 1.6, (128, params))
            points[0] = 0
            points[1] *= 1e-5
            prog = "\n".join(lines)
            (d / "g").write_text(prog)
            (d / "p").write_text("\n".join(" ".join(map(str, p)) for p in points))

            def measure(cmd):
                return tape.bench.measure([*cmd, d / "g", d / "p"])

            ref = np.array(measure(qcmd)[2][1:])[:, 1:]
            # Check the convention for rotations and the chain rule.
            for k in (0, 1, 2):
                assert np.max(abs(ref[k] - dense(prog, points[k]))) < 1e-11
            for i in range(3):
                for name, cmd in cmds[i:] + cmds[:i]:
                    elapsed, rss, rows = measure(cmd)
                    nodes, paths, ns = rows[0][-3:]
                    ok = paths != -1
                    us = ev = eg = ""
                    if ok:
                        data = np.array(rows[1:])
                        assert data.shape == (128, params + 2)
                        us = np.median(data[4:, 0]) / 1e3
                        delta = abs(data[:, 1:] - ref)
                        ev, eg = delta[:, 0].max(), delta[:, 1:].max()
                        assert ev < 1e-11 and eg < 1e-10
                    out.writerow(
                        [
                            n,
                            count,
                            seed,
                            params,
                            name,
                            i,
                            int(ok),
                            int(nodes),
                            ns / 1e6,
                            us,
                            elapsed / 1e6,
                            rss,
                            ev,
                            eg,
                        ]
                    )
                    sys.stdout.flush()


if __name__ == "__main__":
    if sys.argv[1] == "qulacs":
        qulacs(*sys.argv[2:])
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(sys.argv[1], sys.argv[2:], Path(tmp))
