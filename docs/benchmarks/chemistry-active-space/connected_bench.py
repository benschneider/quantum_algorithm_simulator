"""Compare connected determinant generation, stored Hamiltonian columns and direct full CI."""

import argparse
import csv
import ctypes
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

MAX_REFERENCE_BYTES = 1 << 30


def load(prefix):
    with open(str(prefix) + ".bin", "rb") as f:
        n = int(np.fromfile(f, "<u4", count=1)[0])
        h = np.fromfile(f, "<f8", count=n**2).reshape(n, n)
        eri = np.fromfile(f, "<f8").reshape((n,) * 4)
    with np.load(str(prefix) + ".npz", allow_pickle=False) as f:
        meta = {
            k: f[k] for k in ("masks", "amplitudes", "parity", "nuclear", "fci_total")
        }
    return n, h, eri, meta


def connected(lib, n, h, eri):
    from math import comb

    f = ctypes.CDLL(str(lib)).connections
    uints = np.ctypeslib.ndpointer(dtype=np.uint64, flags="C_CONTIGUOUS")
    doubles = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    f.argtypes = (
        ctypes.c_uint32,
        doubles,
        doubles,
        ctypes.c_uint64,
        uints,
        doubles,
        ctypes.c_size_t,
    )
    f.restype = ctypes.c_size_t
    k = n // 2
    v = n - k
    capacity = 1 + 2 * k * v + 2 * comb(k, 2) * comb(v, 2) + (k * v) ** 2
    keys = np.empty(capacity, dtype=np.uint64)
    values = np.empty(capacity)

    def column(d):
        count = f(n, h, eri, d, keys, values, capacity)
        assert 0 < count <= capacity
        return keys[:count], values[:count]

    return column


def stored(n, h, eri, masks):
    from pyscf import fci

    dim = len(masks) ** 2
    order, mat = fci.direct_spin1.pspace(h, eri, n, (n // 2, n // 2), np=dim)
    assert np.array_equal(order, np.arange(dim))
    keys = np.array([a | (b << n) for a in masks for b in masks], dtype=np.uint64)
    positions = {int(d): i for i, d in enumerate(keys)}

    def column(d):
        values = mat[:, positions[d]]
        nonzero = values != 0
        return keys[nonzero], values[nonzero]

    return column


def verify(prefix, lib):
    from pyscf import fci

    n, h, eri, meta = load(prefix)
    masks = list(map(int, meta["masks"]))
    native = connected(lib, n, h, eri)
    addresses = [a | (b << n) for a in masks for b in masks]
    if len(addresses) ** 2 * 8 <= MAX_REFERENCE_BYTES:
        dense = stored(n, h, eri, masks)
    else:
        all_keys = np.asarray(addresses, dtype=np.uint64)
        position = {d: i for i, d in enumerate(addresses)}
        integrals = fci.direct_spin1.absorb_h1e(h, eri, n, (n // 2, n // 2), 0.5)

        def dense(d):
            basis = np.zeros((len(masks), len(masks)))
            basis.flat[position[d]] = 1.0
            image = np.asarray(
                fci.direct_spin1.contract_2e(integrals, basis, n, (n // 2, n // 2))
            ).ravel()
            nz = image != 0.0
            return all_keys[nz], image[nz]

    # Exhaustive at H4/H6, reproducible samples spanning H8's larger sector.
    if n > 6:
        addresses = [
            addresses[i]
            for i in np.random.default_rng(74).choice(len(addresses), 32, replace=False)
        ]
    error, folded_error, folded_columns = 0.0, 0.0, 0
    low = (1 << n) - 1
    for d in addresses:
        keys, values = native(d)
        assert np.all(keys[:-1] < keys[1:]) and d in keys
        rkeys, rvalues = dense(d)
        diff = dict(zip(map(int, rkeys), rvalues))
        for key, val in zip(keys, values):
            diff[int(key)] = diff.get(int(key), 0.0) - val
        error = max(error, max(map(abs, diff.values())))
        if (d & low) <= d >> n:
            # Build the reference independently from both full columns of H.
            # <D+|H|S+> includes every target and source member.
            partner = ((d & low) << n) | (d >> n)
            sources = (d,) if partner == d else (d, partner)
            expected = {}
            for member in sources:
                rk, rv = dense(member)
                for addr, element in zip(map(int, rk), rv):
                    a, b = addr & low, addr >> n
                    canonical = min(a, b) | (max(a, b) << n)
                    scale = np.sqrt(len(sources) * (1 if a == b else 2))
                    expected[canonical] = expected.get(canonical, 0.0) + element / scale
            ck, cv = fold_spin_partners(keys, values, n, d)
            for key, val in zip(map(int, ck), cv):
                expected[key] = expected.get(key, 0.0) - val
            folded_error = max(folded_error, max(map(abs, expected.values())))
            folded_columns += 1
    assert max(error, folded_error) < 1e-10, (prefix, error, folded_error)
    return len(addresses), error, folded_columns, folded_error


def peak_rss():
    scale = 2**20 if sys.platform == "darwin" else 1024
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / scale


def fold_spin_partners(keys, values, n, source):
    """Project a spin-independent column onto normalized symmetric pair orbits."""
    low = (1 << n) - 1
    a, b = keys & low, keys >> n
    canonical = np.minimum(a, b) | (np.maximum(a, b) << n)
    unique, inverse = np.unique(canonical, return_inverse=True)
    summed = np.bincount(inverse, weights=values, minlength=len(unique))
    source_size = 1 if (source & low) == source >> n else 2
    target_size = np.where((unique & low) == unique >> n, 1, 2)
    return unique, summed * np.sqrt(source_size / target_size)


def select(n, meta, column, start, folded, solve_pair_sector=False):
    masks = list(map(int, meta["masks"]))
    negative = sum(1 << i for i, p in enumerate(meta["parity"]) if p < 0)
    parity_mask = np.uint64(negative | (negative << n))
    nuclear = float(meta["nuclear"])
    ref = float(meta["fci_total"])
    if solve_pair_sector:
        state = np.zeros(len(masks))
        state[0] = 1.0
    else:
        state = np.asarray(meta["amplitudes"]).copy()
        state /= np.linalg.norm(state)
    selected = [m | (m << n) for m in masks]
    budgets = {
        4: [6, 12, 18, 20],
        6: list(range(20, 201, 20)),
        8: [70, 140, 280, 560, 1120, 1680, 2240],
        10: [252, 504, 1008, 2016, 4032],
    }[n]
    # Assign row IDs when a selected determinant first reaches an external one.
    index = {}
    row_ids, entries, indptr = [], [], [0]
    register = (1 << n) - 1
    previous = float("inf")
    results = []
    for t, budget in enumerate(budgets):
        assert (2 * len(selected) - len(masks) if folded else len(selected)) == budget
        for det in selected[len(indptr) - 1 :]:
            keys, values = column(det)
            keep = (np.bitwise_count(keys & parity_mask) % 2 == 0) & (values != 0.0)
            keys, values = keys[keep], values[keep]
            if folded:
                keys, values = fold_spin_partners(keys, values, n, det)
            ids = np.fromiter(
                (index.setdefault(int(d), len(index)) for d in keys), np.int32
            )
            row_ids.append(ids)
            entries.append(values)
            indptr.append(indptr[-1] + len(ids))
        hcols = sparse.csc_matrix(
            (np.concatenate(entries), np.concatenate(row_ids), indptr),
            shape=(len(index), len(selected)),
        )
        rows = np.array([index[d] for d in selected])
        if t or solve_pair_sector:
            projected = hcols[rows, :].tocsr()
            initial = np.pad(state, (0, len(selected) - len(state)))
            e, vec = eigsh(projected, k=1, which="SA", v0=initial, tol=1e-12)
            state = vec[:, 0]
            assert np.linalg.norm(projected @ state - e[0] * state) < 1e-8
        image = hcols @ state
        energy = float(image[rows] @ state) + nuclear
        assert ref - 1e-8 <= energy <= previous + 1e-8, (ref, energy, previous)
        previous = energy
        results.append(
            dict(
                selected=budget,
                basis_dim=len(selected),
                reached=len(index),
                stored_entries=hcols.nnz,
                energy_Eh=energy,
                gap_mEh=(energy - ref) * 1000,
                run_seconds=time.perf_counter() - start,
                peak_MiB=peak_rss(),
            )
        )
        if t + 1 == len(budgets):
            break
        present = set(selected)
        priorities = []
        for d, i in index.items():
            a, b = d & register, d >> n
            if a >= b or d in present:
                continue
            partner = b | (a << n)
            other = index.get(partner)
            score = (
                abs(image[i])
                if folded
                else np.hypot(image[i], image[other] if other is not None else 0.0)
            )
            # Deterministic order for symmetry-equivalent choices.
            priorities.append((-round(float(score), 13), a, b))
        priorities.sort()
        pairs = (budgets[t + 1] - budget) // 2
        assert len(priorities) >= pairs
        for _, a, b in priorities[:pairs]:
            selected.append(a | (b << n))
            if not folded:
                selected.append(b | (a << n))
    return results


def worker(prefix, lib, method):
    from pyscf import fci  # Same resident libraries in all measured workers.

    n, h, eri, meta = load(prefix)
    start = time.perf_counter()
    if method == "direct-fci":
        s = fci.direct_spin1.FCI()
        s.conv_tol = 1e-13
        e, _ = s.kernel(h, eri, n, (n // 2, n // 2), ecore=float(meta["nuclear"]))
        assert s.converged and abs(e - float(meta["fci_total"])) < 1e-8
        results = [
            dict(
                selected=len(meta["masks"]) ** 2,
                basis_dim=len(meta["masks"]) ** 2,
                reached="",
                stored_entries="",
                energy_Eh=e,
                gap_mEh=(e - float(meta["fci_total"])) * 1000,
                run_seconds=time.perf_counter() - start,
                peak_MiB=peak_rss(),
            )
        ]
    else:
        column = (
            connected(lib, n, h, eri)
            if method != "stored"
            else stored(n, h, eri, list(map(int, meta["masks"])))
        )
        results = select(
            n, meta, column, start, method in ("folded", "pair-ci"), method == "pair-ci"
        )
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixtures", type=Path)
    p.add_argument("library", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument(
        "--worker", choices=["connected", "folded", "stored", "direct-fci", "pair-ci"]
    )
    p.add_argument("--trials", type=int, default=3)
    p.add_argument("--verify", action="store_true")
    p.add_argument(
        "--seed-control",
        action="store_true",
        help="compare circuit and classical paired seeds on the folded route",
    )
    args = p.parse_args()
    if args.worker:
        print(json.dumps(worker(args.fixtures, args.library, args.worker)))
        return
    cases = sorted(f.with_suffix("") for f in args.fixtures.glob("*.bin"))
    assert cases
    if args.verify:
        report = csv.writer(sys.stdout, lineterminator="\n")
        report.writerow(
            ["case", "columns", "max_error_Eh", "folded_columns", "max_folded_error_Eh"]
        )
        for case in cases:
            report.writerow([case.name, *verify(case, args.library)])
        return
    fields = "case trial method selected basis_dim reached stored_entries energy_Eh gap_mEh run_seconds peak_MiB".split()
    with args.output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fields, lineterminator="\n")
        writer.writeheader()
        for case in cases:
            for trial in range(args.trials):
                methods = ["connected", "folded", "direct-fci"]
                # Preflight the explicit matrix, including only its payload bytes.
                with np.load(str(case) + ".npz") as fixture:
                    if len(fixture["masks"]) ** 4 * 8 <= MAX_REFERENCE_BYTES:
                        methods.insert(2, "stored")
                if args.seed_control:
                    methods = ["folded", "pair-ci"]
                reference = {}
                for method in (
                    methods[trial % len(methods) :] + methods[: trial % len(methods)]
                ):
                    command = [
                        sys.executable,
                        __file__,
                        case,
                        args.library,
                        "--worker",
                        method,
                    ]
                    env = dict(
                        os.environ,
                        OMP_NUM_THREADS="1",
                        OPENBLAS_NUM_THREADS="1",
                        VECLIB_MAXIMUM_THREADS="1",
                    )
                    results = json.loads(subprocess.check_output(command, env=env))
                    for r in results:
                        if method not in ("direct-fci", "pair-ci"):
                            assert (
                                abs(
                                    reference.setdefault(r["selected"], r["energy_Eh"])
                                    - r["energy_Eh"]
                                )
                                < 1e-8
                            )
                        writer.writerow(
                            dict(case=case.name, trial=trial + 1, method=method, **r)
                        )
                    f.flush()
                    last = results[-1]
                    print(
                        case.name,
                        trial + 1,
                        method,
                        last["selected"],
                        f"{last['run_seconds']:.3f}s {last['peak_MiB']:.1f} MiB",
                        flush=True,
                    )


if __name__ == "__main__":
    main()
