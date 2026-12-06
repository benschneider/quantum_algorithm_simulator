"""Matched full Fisher diagnostic at the ten fitted inverse-Ising instances."""

import csv
from pathlib import Path
import sys
from time import perf_counter_ns

import numpy as np

from latent_inverse import engine, fit, instance, observe, source, fisher
from latent_ising import fixture, brute


def reference(x):
    # Propagate first moments tagged by current pair of spins. When a new
    # feature arrives, record its cross moments with all past features.
    spins, p, steps = source(x)
    n = len(x)
    cross = np.empty((n, n))
    rung = spins.prod(axis=1)
    tagged = (p * rung)[None, :]
    cross[0, 0] = 1.0
    v = np.concatenate(
        (
            spins[:, None, :] * spins[None, :, :],
            np.broadcast_to(rung[None, :, None], (4, 4, 1)),
        ),
        axis=2,
    )
    for step in steps:
        a = len(tagged)
        next_ = slice(a, a + 3)
        joint = p[:, None] * step
        block = tagged @ np.einsum("ij,ijf->if", step, v)
        cross[:a, next_] = block
        cross[next_, :a] = block.T
        cross[next_, next_] = np.einsum("ij,ijf,ijg->fg", joint, v, v)
        tagged = np.concatenate((tagged @ step, np.einsum("ij,ijf->fj", joint, v)))
        p = joint.sum(axis=0)
    means = tagged.sum(axis=1)
    return cross - np.outer(means, means)


def check(exe):
    n = 5
    edges, x, *_ = fixture(n, "frustrated")
    p, _ = brute(n, edges, x)
    code = np.arange(len(p))
    v = np.array([1 - 2 * (((code >> i) ^ (code >> j)) & 1) for i, j in edges])
    mark = v - (v @ p)[:, None]
    cov = (mark * p) @ mark.T
    assert np.max(abs(cov - reference(x))) < 1e-13
    with engine(exe, n) as evaluate:
        assert np.max(abs(cov - evaluate(x, "cov")[0])) < 1e-13
        assert np.max(abs(cov - evaluate(x, "fd")[0])) < 1e-8


def run(exe):
    check(exe)
    with (Path(__file__).parent / "latent/inverse.csv").open() as f:
        old = {
            (r["model"], int(r["trial"])): r
            for r in csv.DictReader(f)
            if r["observations"] == "32768"
        }
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "model trial repeat method native_ns matrix_ns diagnostic_ns max_error predicted_rmse reference_rmse observed_rmse".split()
    )
    n = 80
    count = 32768
    edges, *_ = fixture(n, "positive")
    with engine(exe, n) as evaluate:
        for model in ("random", "frustrated"):
            for trial in range(5):
                truth, train, _ = instance(n, edges, model, trial)
                obs = observe(truth, edges, count, train).mean(axis=1)
                x, *_ = fit(evaluate, obs)
                cov = reference(x)

                def predict(mat):
                    vals = np.linalg.eigvalsh(mat)
                    assert vals[0] > 0
                    return np.sqrt(np.mean(1 / vals) / count)

                ref = predict(cov)
                observed = np.mean((x - truth) ** 2) ** 0.5
                # Allow numerical differences across BLAS/optimizer versions.
                assert abs(observed - float(old[model, trial]["rmse"])) < 2e-5
                methods = ["cov", "fd", "python_fd"]
                for repeat in range(-1, 5):
                    j = (trial + repeat) % 3
                    for method in methods[j:] + methods[:j]:
                        start = perf_counter_ns()
                        if method == "python_fd":
                            mat, ns = fisher(evaluate, x), ""
                        else:
                            mat, ns = evaluate(x, method)
                        wall = perf_counter_ns() - start
                        pred = predict(mat)
                        total = perf_counter_ns() - start
                        err = np.max(abs(mat - cov))
                        assert err < (1e-11 if method == "cov" else 1e-8)
                        assert abs(pred / ref - 1) < (
                            1e-10 if method == "cov" else 1e-6
                        )
                        if repeat >= 0:
                            out.writerow(
                                [
                                    model,
                                    trial,
                                    repeat,
                                    method,
                                    ns,
                                    wall,
                                    total,
                                    err,
                                    pred,
                                    ref,
                                    observed,
                                ]
                            )
                    sys.stdout.flush()


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve())
