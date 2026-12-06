"""Per-bond uncertainty from an implicit inverse of the conditional covariance."""

import csv
from pathlib import Path
import sys
from time import perf_counter_ns

import numpy as np
from scipy.linalg import cholesky
from scipy.linalg.lapack import dtrtri

from latent_inverse import engine, fit, instance, observe
from latent_ising import fixture
from latent_covariance import reference


def dense(cov):
    inv, info = dtrtri(cholesky(cov, lower=True), lower=1, overwrite_c=1)
    assert info == 0
    return np.einsum("ij,ij->j", inv, inv)


def run(exe):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "spins bonds model trial repeat method native_ns total_ns coefficients max_diag_rel max_se_abs predicted_rmse solve_residual solve_rel condition".split()
    )
    count = 32768
    for n in [5, 10, 20, 40, 80]:
        edges, *_ = fixture(n, "positive")
        with engine(exe, n) as evaluate:
            for model in ("random", "frustrated"):
                for trial in range(5):
                    truth, train, _ = instance(n, edges, model, trial)
                    obs = observe(truth, edges, count, train).mean(axis=1)
                    x, *_ = fit(evaluate, obs)
                    cov = reference(x)
                    inv = np.linalg.inv(cov)
                    diag = np.diag(inv)
                    vals = np.linalg.eigvalsh(cov)
                    cond = vals[-1] / vals[0]
                    rhs = ((np.arange(len(x)) * 17 % 31) - 15) / 16
                    sol = evaluate(x, "solve")[0][:-1]
                    res = np.max(abs(cov @ sol - rhs))
                    rel = np.linalg.norm(sol - inv @ rhs) / np.linalg.norm(inv @ rhs)
                    assert max(res, rel) < 1e-9
                    for repeat in range(-1, 7):
                        methods = ["precision", "cholesky", "eigen"]
                        j = (repeat + trial) % 3
                        for method in methods[j:] + methods[:j]:
                            start = perf_counter_ns()
                            a, ns = evaluate(
                                x, "precision" if method == "precision" else "cov"
                            )
                            coef = len(x) ** 2
                            if method == "precision":
                                coef = int(a[-1])
                                d = a[:-1]
                            elif method == "cholesky":
                                d = dense(a)
                            else:
                                # Prior benchmark only requested the pooled error.
                                d = 1 / np.linalg.eigvalsh(a)
                            pred = np.sqrt(d.mean() / count)
                            se = np.sqrt(d / count) if method != "eigen" else None
                            total = perf_counter_ns() - start
                            assert abs(pred / np.sqrt(diag.mean() / count) - 1) < 1e-10
                            err = serr = ""
                            if se is not None:
                                err = np.max(abs(d / diag - 1))
                                serr = np.max(abs(se - np.sqrt(diag / count)))
                                assert err < 1e-10
                            if repeat >= 0:
                                out.writerow(
                                    [
                                        2 * n,
                                        len(x),
                                        model,
                                        trial,
                                        repeat,
                                        method,
                                        ns,
                                        total,
                                        coef,
                                        err,
                                        serr,
                                        pred,
                                        res,
                                        rel,
                                        cond,
                                    ]
                                )
                    sys.stdout.flush()


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve())
