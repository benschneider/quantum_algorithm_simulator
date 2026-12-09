"""Patch diagnostic: score both candidate layouts against the exact next window.

python strip_select_oracle.py SOURCE.py --ideal-24 IDEAL.npy > strip_select_oracle.json
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

from strip_full import LIMIT, guarded_worker, peak_rss
from strip_window_full import single_thread_env


def dense(state):
    from strip_width import half_matrices
    left, right = half_matrices(state.a)
    return (left @ right).ravel()


def exact_window(state, groups, window):
    """The tested alternate orientation puts every gate in a single strip."""
    import cirq
    import numpy as np
    from strip_moving_direct import flatten, reorder

    sites = {q: i for i, group in enumerate(groups) for q in group}
    ops = [[] for _ in groups]
    for op in window.all_operations():
        indices = {sites[q] for q in op.qubits}
        if len(indices) != 1:
            raise ValueError("window does not factor in alternate orientation")
        ops[indices.pop()].append(op)
    dims = tuple(1 << len(g) for g in groups)
    vector = reorder(dense(state), flatten(state.groups), flatten(groups)).reshape(dims)
    for i, (group, gates) in enumerate(zip(groups, ops, strict=True)):
        unitary = cirq.Circuit(gates).unitary(qubit_order=group)
        front = np.moveaxis(vector, i, 0)
        vector = np.moveaxis((unitary @ front.reshape(dims[i], -1)).reshape(front.shape), 0, i)
    return vector.ravel()


def fidelity(exact, target_order, state):
    import numpy as np
    from strip_moving_direct import flatten, reorder
    vector = reorder(dense(state), flatten(state.groups), target_order)
    return float(abs(np.vdot(vector, exact))**2)


def run(source, ideal24, columns, cap):
    import cirq
    import numpy as np
    from depth_reference import DIGEST
    from strip_moving import choose_groups, regroup
    from strip_moving_direct import flatten, reorder
    from strip_mps import StripMPS
    from strip_width import geometry, score
    from strip_window import with_cap
    from strip_window_exact import IDEAL_24_SHA256, check_norm

    wires, cols, order, _, circuit = geometry(source, columns, "columns")
    _, rows, _, _, _ = geometry(source, columns, "rows")
    layouts = (tuple(map(tuple, cols)), tuple(map(tuple, rows)))
    current = layouts[0]
    state = StripMPS(current, cap)
    start = perf_counter()
    trace = []
    for i in range(0, len(circuit), 8):
        window = circuit[i:i + 8]
        target = choose_groups(layouts, current, window)
        row = dict(first_moment=i+1, last_moment=i+len(window), proposed=target != current)
        if target == current:
            state.evolve(window, schedule="by-cut")
        else:
            target_order = flatten(target)
            exact = exact_window(state, target, window)
            check_norm(exact)
            if columns == 3:
                before = reorder(dense(state), flatten(current), target_order)
                control = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
                    window, qubit_order=target_order, initial_state=before).final_state_vector
                np.testing.assert_allclose(exact, control, atol=1e-12, rtol=0)
            stay = with_cap(state, cap)
            stay.evolve(window, schedule="by-cut")
            change, _ = regroup(with_cap(state, cap), target, cap)
            change.evolve(window, schedule="by-cut")
            keep_f = fidelity(exact, target_order, stay)
            change_f = fidelity(exact, target_order, change)
            del exact
            row.update(stay_fidelity=keep_f, switch_fidelity=change_f)
            if change_f > keep_f + 1e-12:
                current, state = target, change
                row["switched"] = True
            else:
                state = stay
                row["switched"] = False
        row["final_layout"] = "columns" if current == layouts[0] else "rows"
        trace.append(row)
    elapsed = perf_counter() - start
    evol_rss = peak_rss()
    reference_digest = None
    if columns == 6:
        with ideal24.open('rb') as handle:
            reference_digest = hashlib.file_digest(handle, "sha256").hexdigest()
        if reference_digest != IDEAL_24_SHA256:
            raise ValueError("24-wire ideal digest mismatch")
        ideal = np.load(ideal24, mmap_mode="r")
    else:
        ideal = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
            circuit, qubit_order=order).final_state_vector
    check_norm(ideal)
    native = flatten(current)
    metrics = score(reorder(ideal, order, native), state.a)
    if columns == 3 and metrics["max_abs_amplitude_error"] > 2e-12:
        raise ArithmeticError("12-wire untruncated control mismatch")
    if peak_rss() > LIMIT:
        raise MemoryError("peak process RSS exceeded 4 GiB")
    return dict(source_sha256=DIGEST, qubits=len(order),
                cap=cap, native_order=[wires.index(q) for q in native], gates=sum(1 for _ in circuit.all_operations()),
                moments=len(circuit), checked_outputs=len(ideal), checked_ideal_file_sha256=reference_digest,
                native_layout=trace[-1]["final_layout"], windows=trace, score=metrics,
                evolution_and_diagnostic_seconds=elapsed, evolution_peak_rss_bytes=evol_rss,
                peak_through_scoring_bytes=peak_rss())


def add_archived_comparisons(rows):
    base = Path(__file__).parent
    for row in rows:
        suffix = "" if row["cap"] == 32 else str(row["cap"])
        peers = {}
        for prefix, method in (("strip_moving_patch", "fixed"), ("strip_select_patch", "select")):
            path = base / f"{prefix}{suffix}.json"
            archive = json.loads(path.read_text())
            match, = [r for r in archive["runs"] if r["method"] == method and
                      r["qubits"] == row["qubits"] and r["cap"] == row["cap"] and
                      r["moments"] == row["moments"] and r.get("family", "source") == "source"]
            if match.get("source_sha256", archive.get("source_sha256")) != row["source_sha256"]:
                raise ValueError("archived comparison uses a different source")
            peers[method] = dict(report=path.name, score=match["score"],
                                 evolution_seconds=match["evolution_seconds"])
        row["comparisons"] = peers


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--ideal-24", type=Path, required=True)
    p.add_argument("--case", choices=("12x32", "20x32", "24x32", "20x128", "24x128"))
    args = p.parse_args()
    if args.case:
        width, cap = map(int, args.case.split("x"))
        result = run(args.source, args.ideal_24, width//4, cap)
    else:
        cmd = [sys.executable, __file__, *sys.argv[1:]]
        env = single_thread_env()
        rows = [guarded_worker([*cmd, "--case", case], env)
                for case in ("12x32", "20x32", "24x32", "20x128", "24x128")]
        replay = guarded_worker([*cmd, "--case", "20x32"], env)
        original = next(row for row in rows if row["qubits"] == 20 and row["cap"] == 32)
        if original["score"] != replay["score"] or original["windows"] != replay["windows"]:
            raise ArithmeticError("20-wire replay changed decisions or final scores")
        add_archived_comparisons(rows)
        result = dict(runs=rows, replayed_20_cap32_score_and_decisions=True, rss_budget_bytes=LIMIT, threads=1,
                      policy="Maximize current eight-moment fidelity against exact incoming-state evolution. "
                             "Stay on ties within 1e-12. No final-state reference accessed during routing.")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
