"""One blind correction per circuit. Qulacs owns the hidden offsets."""

import csv
from contextlib import contextmanager
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from eight_offsets import ladder, edge_state
from reference_shots import state, circuit, N

CAL = 4096
EVAL = 16384
RATE = 0.01
SEED = 47901
H = np.bitwise_count(np.arange(1 << N, dtype=np.uint32)).astype(int)
ZERO = (1 - RATE) ** (N - H) * RATE**H


def rng(trial, stage):
    return np.random.default_rng(np.random.SeedSequence([SEED, trial, stage]))


def cases():
    r = rng(0, 0)
    signs = 1 - 2 * ((np.arange(256)[:, None] >> np.arange(8)) & 1)
    nominal = signs * r.uniform(0.03, 0.09, (256, 8))
    weak = signs[r.permutation(256)[:64]] * r.uniform(0.003, 0.009, (64, 8))
    all_ = [
        (name, v)
        for name, rows in [
            ("nominal", nominal),
            ("weak", weak),
            ("zero", np.zeros((64, 8))),
        ]
        for v in rows
    ]
    return [all_[j] for j in r.permutation(len(all_))]


@contextmanager
def estimator(exe, layout):
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "circuit"
        path.write_text(layout)
        with subprocess.Popen(
            [exe, path, "8", "feedback", str(CAL)],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
        ) as worker:
            changes = worker.stdout.readline().strip().split(",")
            assert len(changes) == 26

            def estimate(shots):
                assert len(shots) == CAL
                worker.stdin.write(" ".join(map(str, shots)) + "\n")
                worker.stdin.flush()
                delta = np.array(list(map(float, worker.stdout.readline().split())))
                assert delta.shape == (8,) and np.isfinite(delta).all()
                return delta

            try:
                yield changes, estimate
            finally:
                worker.stdin.close()
        assert worker.returncode == 0


def prob(seq, v):
    p = np.abs(state(seq, v)) ** 2
    assert abs(p.sum() - 1) < 1e-12
    return p / p.sum()


def draw(p, n, trial, stage):
    random = rng(trial, stage)
    ids = random.choice(len(p), size=n, p=p).astype(np.uint32)
    clean = int((ids == 0).sum())
    for b in range(N):
        ids ^= (random.random(n) < RATE).astype(np.uint32) << b
    return clean, ids


def run(exe):
    layout, pulses = ladder()
    gates = layout.splitlines()[2:]
    original = circuit(dict(gates=gates))
    assert prob(original, np.zeros(8))[0] > 1 - 1e-14
    out = None
    with estimator(exe, layout) as (basis, estimate):
        cal = circuit(dict(gates=gates + basis))
        for trial, (name, v) in enumerate(cases()):
            # Nothing hidden, including the noise rate and case label, enters estimate().
            _, bits = draw(prob(cal, v), CAL, trial, 1)
            delta = estimate(bits)
            row = dict(
                trial=trial, cohort=name, calibration_shots=CAL, evaluation_shots=EVAL
            )
            for i in range(8):
                row[f"offset{i}"] = v[i]
                row[f"correction{i}"] = delta[i]
            baseline = prob(original, v)
            corrected = prob(original, v + delta)
            for arm, stage, p, angles in [
                ("before", 2, baseline, v),
                ("after", 3, corrected, v + delta),
                ("sham", 4, baseline, v),
            ]:
                ref = edge_state(pulses, angles)[0, 0] ** 2
                assert abs(p[0] - ref) < 1e-12
                clean, ids = draw(p, EVAL, trial, stage)
                row[arm + "_returns"] = int((ids == 0).sum())
                row[arm + "_clean_returns"] = clean
                row[arm + "_ideal"] = p[0]
                row[arm + "_noisy"] = float(p @ ZERO)
                row[arm + "_ref_error"] = abs(p[0] - ref)
            if out is None:
                out = csv.DictWriter(
                    sys.stdout, fieldnames=list(row), lineterminator="\n"
                )
                out.writeheader()
            out.writerow(row)


if __name__ == "__main__":
    if len(sys.argv) > 2:
        SEED = int(sys.argv[2])
    run(Path(sys.argv[1]).resolve())
