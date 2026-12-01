"""Check unaligned complex amplitudes; run after run.py with Qulacs and NumPy."""

import csv
import os
import subprocess

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", RAYON_NUM_THREADS="1")
import numpy as np
from qulacs import QuantumState
from qulacs.gate import RX, RY, CNOT
from run import WORK, HERE, WIDTHS, DEPTHS, ROUTES, args


def reference(n, depth):
    state = QuantumState(n)
    for line in (WORK / f"{n}.ops").read_text().splitlines():
        layer, op, wire, value = line.split()
        if int(layer) >= 2 * depth:
            break
        q = int(wire)
        if op == "CX":
            gate = CNOT(q, int(value))
        else:
            # Qulacs RX/RY use exp(+i theta P/2); Quantsim uses the negative sign.
            angle = -float(np.float32(value))
            gate = (RX if op == "RX" else RY)(q, angle)
        gate.update_quantum_state(state)
    return state.get_vector()


def values(n, d, route):
    return np.fromstring((WORK / f"{n}-{d}-{route}.values").read_text(), sep=",")


def main():
    with (HERE / "accuracy.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "width",
                "rounds",
                "route",
                "reference",
                "amplitudes",
                "max_abs_error",
                "vector_l2_error",
                "max_marginal_error",
                "norm_squared",
            ]
        )
        for n in WIDTHS:
            for d in DEPTHS:
                if n <= 21:
                    ref = reference(n, d)
                    assert abs(np.vdot(ref, ref).real - 1) < 1e-10
                    marg = np.array(
                        [
                            np.sum(np.abs(ref.reshape(-1, 2, 1 << q)[:, 1, :]) ** 2)
                            for q in (0, n // 2, n - 1)
                        ]
                    )
                    for route in ROUTES:
                        out = WORK / "vector.bin"
                        subprocess.run(
                            args(n, d, route) + [str(out)],
                            capture_output=True,
                            text=True,
                            check=True,
                        )
                        state = np.fromfile(out, dtype="<c16")
                        assert state.size == ref.size
                        probes = np.loadtxt(WORK / f"{n}.idx", dtype=int)
                        v = values(n, d, route)
                        assert np.array_equal(state[probes], v[3::2] + 1j * v[4::2])
                        delta = state - ref
                        errors = (
                            np.max(abs(delta)),
                            np.linalg.norm(delta),
                            np.max(abs(v[:3] - marg)),
                        )
                        assert np.all(np.isfinite(errors))
                        writer.writerow(
                            [
                                n,
                                d,
                                route,
                                "Qulacs complex128",
                                state.size,
                                *errors,
                                np.vdot(state, state).real,
                            ]
                        )
                        out.unlink()
                else:
                    a = values(n, d, "dense")
                    for route in ("auto", "grouped"):
                        b = values(n, d, route)
                        err = np.max(np.hypot(b[3::2] - a[3::2], b[4::2] - a[4::2]))
                        marg = np.max(abs(b[:3] - a[:3]))
                        assert np.isfinite(err) and np.isfinite(marg)
                        writer.writerow(
                            [
                                n,
                                d,
                                route,
                                "Quantsim dense",
                                len(b[3::2]),
                                err,
                                "",
                                marg,
                                "",
                            ]
                        )
                    assert np.array_equal(values(n, d, "auto"), values(n, d, "grouped"))
                f.flush()


if __name__ == "__main__":
    main()
