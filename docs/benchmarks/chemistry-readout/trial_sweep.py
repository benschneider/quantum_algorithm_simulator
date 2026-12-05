"""H₂ signed trial circuits with a persistent Ry/CX layout per geometry worker."""

import csv
import hashlib
import json
import os
import queue
import struct
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path
from threading import Event, Thread
from time import perf_counter

import psutil

HERE = Path(__file__).resolve().parent
SIZES = {"cc-pvtz": 28, "cc-pvqz": 60}
DISTANCES = (0.5, 0.7, 0.75, 0.8, 1.0, 1.5, 2.0, 2.5, 2.85)
for key in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[key] = "1"


INTEGRAL_MODE = os.getenv("H2_INTEGRALS", "bounded")
if INTEGRAL_MODE not in {"original", "slab", "bounded"}:
    raise ValueError("H2_INTEGRALS must be original, slab or bounded")
# Per-process PySCF transformation hints in decimal MB, not a cap on RSS.
BOUNDED_OPTIONS = dict(max_memory=32, ioblk_size=4)

STAGES = ("rhf_s", "integrals_s", "layout_s", "action_s", "optimizer_s", "trial_other_s")


def original(worker, folder, vector, stats):
    from pair_orbitals import encode

    start = perf_counter()
    n, padded, gates = encode(vector)
    stats["encode_s"] += perf_counter() - start
    g, q, amps = [folder / name for name in ("gates", "addresses", "amps")]
    g.write_text("\n".join(gates))
    q.write_text("\n".join(map(str, range(len(padded)))))
    with subprocess.Popen(
        [worker, str(n), g, q, amps], stdout=subprocess.PIPE, text=True
    ) as proc:
        print(proc.pid, flush=True)
        _, ms = proc.stdout.read().strip().split(",")
    if proc.returncode:
        raise RuntimeError("original circuit failed")
    stats["native_api_s"] += float(ms) / 1000
    return amps.read_bytes()


def cached(proc, vector, stats, *, workspace=None):
    import numpy as np
    from pair_orbitals import branch_angles

    size = 1 << (len(vector) - 1).bit_length()
    start = perf_counter()
    if workspace is None:
        padded = np.pad(vector, (0, size - len(vector)))
        frame = np.concatenate(list(branch_angles(padded))).astype("<f8").tobytes()
    else:
        frame = workspace.frame(vector)
    stats["encode_s"] += perf_counter() - start
    proc.stdin.write(frame)
    proc.stdin.flush()
    bind, api = struct.unpack("<dd", proc.stdout.read(16))
    stats["encode_s"] += bind
    stats["native_api_s"] += api
    raw = proc.stdout.read(16 * size)
    return raw


def trial(prepare, vector, stats):
    import numpy as np

    raw = prepare(vector, stats)
    assert len(raw) == 16 * (1 << (len(vector) - 1).bit_length())
    stats["digests"].append(hashlib.sha256(raw).hexdigest())
    result = np.frombuffer(raw, "<c16")
    assert np.max(abs(result.imag)) < 1e-12
    norm = np.linalg.norm(result)
    assert (
        abs(norm - 1) < 1e-4
        and np.linalg.norm(result[len(vector) :]) ** 2 / norm**2 < 1e-10
    )
    state = result[: len(vector)].real.copy()
    state /= np.linalg.norm(state)
    assert np.max(abs(state - vector)) < 1e-5
    return state


def operator_layout(packed, n):
    """Expand pair-indexed (ij|kl) into a contiguous (ik, jl) operator."""
    import numpy as np
    from pyscf import lib

    m = n * (n + 1) // 2
    assert packed.shape == (m, m) and packed.dtype == np.float64
    result = np.empty((n, n, n, n))
    scratch = np.empty((n, n, n))
    ids = np.arange(n)
    for i in range(n):
        hi = np.maximum(i, ids)
        rows = hi * (hi + 1) // 2 + np.minimum(i, ids)
        # Each of the n (i,j) rows contains a triangular (k,l) matrix.
        lib.unpack_tril(packed[rows], out=scratch)
        result[i] = scratch.transpose(1, 0, 2)
    return result.reshape(n * n, n * n)


def point(distance, prepare, orbital_basis, stats):
    import numpy as np
    from pyscf import ao2mo, gto, scf
    from scipy.linalg import eigh

    begin = perf_counter()
    mol = gto.M(
        atom=[("H", (0, 0, 0)), ("H", (0, 0, distance))],
        unit="Angstrom",
        basis=orbital_basis,
        verbose=0,
    )
    mf = scf.RHF(mol).run(conv_tol=1e-13)
    assert mf.converged
    mo = mf.mo_coeff
    h = mo.T @ mf.get_hcore() @ mo
    n = len(h)
    assert n == SIZES[orbital_basis] and mol.nelec == (1, 1)
    rhf_done = perf_counter()
    options = BOUNDED_OPTIONS if INTEGRAL_MODE == "bounded" else {}
    packed = ao2mo.kernel(mol, mo, **options)
    integrals_done = perf_counter()
    if INTEGRAL_MODE == "original":
        eri = ao2mo.restore(1, packed, n)
        del packed
        coulomb = np.ascontiguousarray(eri.transpose(0, 2, 1, 3)).reshape(n * n, n * n)
    else:
        coulomb = operator_layout(packed, n)
        del packed

    layout_done = perf_counter()
    trial_s = action_s = 0.0

    def action(vector):
        nonlocal action_s
        started = perf_counter()
        c = vector.reshape(n, n)
        result = (h @ c + c @ h.T).ravel() + coulomb @ vector + mol.energy_nuc() * vector
        action_s += perf_counter() - started
        return result

    diag = (
        (np.diag(h)[:, None] + np.diag(h)[None, :]).ravel()
        + coulomb.diagonal()
        + mol.energy_nuc()
    )
    start = np.zeros(n * n)
    start[0] = 1
    assert abs(start @ action(start) - mf.e_tot) < 1e-10
    basis, actions = [], []
    direction = start
    for step in range(1, 61):
        basis.append(direction)
        actions.append(action(direction))
        b = np.array(basis)
        projected = b @ np.array(actions).T
        assert np.max(abs(projected - projected.T)) < 1e-10
        _, vectors = eigh(projected, subset_by_index=[0, 0])
        target = vectors[:, 0] @ b
        if target[0] < 0:
            target *= -1
        started = perf_counter()
        state = trial(prepare, target, stats)
        trial_s += perf_counter() - started
        applied = action(state)
        energy = state @ applied
        residual = applied - energy * state
        rnorm = np.linalg.norm(residual)
        if rnorm < 3e-6:
            break
        denom = energy - diag
        denom[abs(denom) < 1e-6] = -1e-6
        direction = residual / denom
        for _ in range(2):
            direction -= (b @ direction) @ b
        direction /= np.linalg.norm(direction)
    else:
        raise RuntimeError(f"unconverged at {distance}: {rnorm}")
    stats.update(
        rhf_s=rhf_done - begin,
        integrals_s=integrals_done - rhf_done,
        layout_s=layout_done - integrals_done,
        action_s=action_s,
        optimizer_s=perf_counter() - layout_done - trial_s - action_s,
        trial_other_s=trial_s - stats["encode_s"] - stats["native_api_s"],
    )
    return float(energy), float(rnorm)


def serve(worker, basis, mode):
    from functools import partial
    import pair_orbitals  # noqa: F401 -- warm equal dependencies before the ready signal

    wires = (SIZES[basis] ** 2 - 1).bit_length()
    proc = None
    with ExitStack() as stack:
        if mode == "original":
            folder = Path(stack.enter_context(tempfile.TemporaryDirectory()))
            prepare = partial(original, worker, folder)
        else:
            proc = stack.enter_context(
                subprocess.Popen(
                    [worker, str(wires), mode], stdin=subprocess.PIPE, stdout=subprocess.PIPE
                )
            )
            assert proc.stdout.read(1) == b"R"
            from angle_workspace import AngleWorkspace
            workspace = AngleWorkspace(SIZES[basis] ** 2) if mode == "workspace" else None
            prepare = partial(cached, proc, workspace=workspace)
        print(proc.pid if proc else 0, flush=True)
        for line in sys.stdin:
            d = float(line)
            stats = dict(angstrom=d, encode_s=0.0, native_api_s=0.0, digests=[])
            stats["energy_Eh"], stats["residual_Eh"] = point(d, prepare, basis, stats)
            print(json.dumps(stats), flush=True)
    if proc and proc.returncode:
        raise RuntimeError(f"native worker exited {proc.returncode}")


def sweep(worker, basis, count, mode, reference):
    jobs = queue.Queue()
    # Stretched geometries generally take more Davidson trials. Start with these.
    for d in reversed(DISTANCES):
        jobs.put(d)

    def dispatch(proc):
        rows = []
        while True:
            try:
                d = jobs.get_nowait()
            except queue.Empty:
                return rows
            dispatched = perf_counter()
            print(d, file=proc.stdin, flush=True)
            row = json.loads(proc.stdout.readline())
            while isinstance(row, int):
                track_native(proc, row)
                row = json.loads(proc.stdout.readline())
            row["assigned_s"] = perf_counter() - dispatched
            assert d == row["angstrom"]
            rows.append(row)

    done = Event()
    peak = 0
    processes = [psutil.Process()]

    native = {}

    def track_native(proc, pid):
        if pid:
            try:
                native[proc.pid] = psutil.Process(pid)
            except psutil.NoSuchProcess:
                pass

    def monitor():
        nonlocal peak
        while not done.is_set():
            resident = 0
            for p in list(processes) + list(native.values()):
                try:
                    resident += p.memory_info().rss
                except psutil.NoSuchProcess:
                    pass
            peak = max(peak, resident)
            done.wait(0.01)

    start = perf_counter()
    sampler = Thread(target=monitor)
    sampler.start()
    try:
        with ExitStack() as stack:
            clients = []
            for _ in range(count):
                proc = stack.enter_context(
                    subprocess.Popen(
                        [sys.executable, __file__, "serve", worker, basis, mode],
                        stdin=subprocess.PIPE,
                        stdout=subprocess.PIPE,
                        text=True,
                    )
                )
                clients.append(proc)
                processes.append(psutil.Process(proc.pid))
            for proc in clients:
                track_native(proc, int(proc.stdout.readline()))
            measure_load = os.getenv("H2_LOAD") == "1" and mode != "original"

            def cpu_snapshot():
                def seconds(p):
                    times = p.cpu_times()
                    return times.user + times.system

                return [(seconds(p), seconds(native[p.pid])) for p in processes[1:]]

            if measure_load:
                before = cpu_snapshot()
            ready = perf_counter()
            with ThreadPoolExecutor(max_workers=count) as pool:
                batches = list(pool.map(dispatch, clients))
            completed = perf_counter()
            if measure_load:
                after = cpu_snapshot()
            for proc in clients:
                proc.stdin.close()
        if any(p.returncode for p in clients):
            raise RuntimeError("geometry process failed")
    finally:
        done.set()
        sampler.join()
    rows = [item for batch in batches for item in batch]
    assert sorted(r["angstrom"] for r in rows) == list(DISTANCES)
    for row in rows:
        r = reference[basis, row["angstrom"]]
        # Digest the ordered list of hashes of complete little-endian complex128
        # outputs, before normalization, including padded addresses.
        digest = hashlib.sha256("".join(row["digests"]).encode()).hexdigest()
        assert abs(row["energy_Eh"] - float(r["fci_Eh"])) < 1e-9
        if mode == "original":
            # Establish a local bitwise reference for different BLAS/libm builds.
            r.update(trial_digest=digest, energy_Eh=row["energy_Eh"])
            continue
        assert digest == r["trial_digest"], (
            basis,
            row["angstrom"],
            "different trial amplitudes",
        )
        assert row["energy_Eh"] == float(r["energy_Eh"])
    profile = {}
    if os.getenv("H2_LOAD") == "1":
        for i, label in enumerate(("python", "native")):
            profile[f"{label}_cpu_s_per_worker"] = (
                "/".join(f"{a[i] - b[i]:.6f}" for a, b in zip(after, before))
                if measure_load else ""
            )
    if os.getenv("H2_PROFILE") == "1":
        profile["integral_mode"] = INTEGRAL_MODE
        profile.update({k: sum(r[k] for r in rows) for k in STAGES})
    return dict(
        basis=basis,
        mode=mode,
        workers=count,
        ready_s=completed - ready,
        launch_to_result_s=completed - start,
        peak_MiB=peak / 2**20,
        encode_s=sum(r["encode_s"] for r in rows),
        native_api_s=sum(r["native_api_s"] for r in rows),
        **profile,
        trials_per_worker="/".join(
            str(sum(len(r["digests"]) for r in b)) for b in batches
        ),
        assigned_s_per_worker="/".join(
            f'{sum(r["assigned_s"] for r in b):.6f}' for b in batches
        ),
    )


if __name__ == "__main__":
    if sys.argv[1] == "serve":
        serve(*sys.argv[2:])
    elif sys.argv[1] == "build":
        sys.path.insert(0, str(HERE.parent / "mixed-boundary"))
        from run import build

        folder = Path(sys.argv[2]).resolve()
        folder.mkdir(exist_ok=True, parents=True)
        build(folder, HERE / "trial_worker.rs")
        legacy = folder / "legacy"
        legacy.mkdir(exist_ok=True)
        build(legacy, HERE.parent / "cut-rank-tree/wide-public/lookup.rs", ("libc",))
    else:
        writer = None
        with (HERE / "trial-reference.csv").open() as source:
            reference = {
                (r["basis"], float(r["angstrom"])): r for r in csv.DictReader(source)
            }
        for spec in sys.argv[2:]:
            mode = "original" if spec == "original" else "workspace"
            if spec.startswith(("rebuild:", "workspace:", "cached:")):
                mode, spec = spec.split(":", 1)
            count = 1 if mode == "original" else int(spec)
            worker = Path(sys.argv[1]) / (
                "legacy/worker" if mode == "original" else "worker"
            )
            if not 1 <= count <= len(DISTANCES):
                raise ValueError("worker count must be 1 to 9")
            for basis in SIZES:
                result = sweep(worker, basis, count, mode, reference)
                if writer is None:
                    writer = csv.DictWriter(
                        sys.stdout, fieldnames=result, lineterminator="\n"
                    )
                    writer.writeheader()
                writer.writerow(result)
                sys.stdout.flush()
