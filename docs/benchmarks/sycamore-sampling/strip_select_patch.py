"""Score a decision to move strip boundaries against full Cirq patch distributions."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import sys
import tempfile
import time

from depth_reference import DIGEST
from strip_full import LIMIT, guarded_worker, peak_rss
from strip_window_full import single_thread_env

SEED = 49171


def heldout(moments, columns):
    import cirq
    import numpy as np

    rng = np.random.default_rng([SEED, columns])
    result = []
    for moment in moments:
        ops = list(moment)
        gates = [op.gate for op in ops if len(op.qubits) == 1]
        permutation = iter(rng.permutation(len(gates)))
        result.append(cirq.Moment(gates[next(permutation)].on(*op.qubits)
                                  if len(op.qubits) == 1 else op for op in ops))
    return cirq.Circuit(result)


def worker(args):
    import cirq
    import numpy as np
    from strip_width import geometry, score
    from strip_window_exact import check_norm

    wires, groups, order, _, circuit = geometry(args.source, args.columns, "columns")
    if args.family == "heldout":
        circuit = heldout(circuit, args.columns)
    circuit = circuit[:args.depths[0]]

    if args.worker == "reference":
        ideal = cirq.Simulator(dtype=np.complex128, split_untangled_states=False).simulate(
            circuit, qubit_order=order).final_state_vector
        check_norm(ideal)
        np.save(args.reference, ideal)
        with args.reference.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        return dict(sha256=digest, reference_peak_rss_bytes=peak_rss())

    start = time.perf_counter()
    if args.worker == "select":
        from strip_select import evolve_select
        state, info = evolve_select(groups, circuit, args.cap, lookahead=args.lookahead, factor_prune=args.lookahead)
    elif args.worker == "moving-native":
        from strip_moving import evolve_moving
        state, info = evolve_moving(groups, circuit, args.cap, return_to_columns=False)
    else:
        from strip_mps import StripMPS
        state = StripMPS(groups, args.cap)
        state.evolve(circuit, schedule="by-cut")
        info = dict(truncations=state.truncations, splits=state.splits)
    elapsed = time.perf_counter() - start
    if args.worker == "select" and info["gates"] != sum(1 for _ in circuit.all_operations()):
        raise AssertionError("selector did not cover every source gate")
    evolution_rss = peak_rss()
    score_order = [q for g in state.groups for q in g]
    if sorted(order) != sorted(score_order) or state.center != 0 or max(t.shape[-1] for t in state.a) > args.cap:
        raise ValueError("invalid returned state")
    with args.reference.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != args.digest:
        raise ValueError("reference digest mismatch")
    ideal = np.load(args.reference, mmap_mode="r")
    if ideal.shape != (1 << len(order),):
        raise ValueError("wrong width")
    if order != score_order:
        ideal = ideal.reshape((2,) * len(order)).transpose([order.index(q) for q in score_order]).ravel()
    check_norm(ideal)
    metrics = score(ideal, state.a)
    return dict(family=args.family, seed=SEED if args.family == "heldout" else None, method=args.worker,
                qubits=len(order), cap=args.cap, outputs_scored=ideal.size, moments=len(circuit),
                gates=sum(1 for _ in circuit.all_operations()), wire_order=[wires.index(q) for q in score_order],
                evolution_seconds=elapsed, evolution_peak_rss_bytes=evolution_rss, scoring_peak_rss_bytes=peak_rss(),
                reference_npy_sha256=digest, score=metrics, diagnostics=info,
                cirq_version=cirq.__version__, numpy_version=np.__version__)


def audit_window(source, family):
    import cirq
    import numpy as np
    from strip_moving import regroup
    from strip_select import Loss, evolve_branch, evolve_select
    from strip_width import geometry, half_matrices, score
    from strip_window import with_cap

    _, cols, order, _, circuit = geometry(source, 5, "columns")
    if family == "heldout":
        circuit = heldout(circuit, 5)
    incoming, _ = evolve_select(cols, circuit[:24], 32, lookahead=True, factor_prune=True)
    native_order = [q for g in incoming.groups for q in g]
    if native_order == order:
        raise AssertionError("expected row-oriented input to the audited decision")
    left, right = half_matrices(incoming.a)
    initial = (left @ right).ravel()
    sim = cirq.Simulator(dtype=np.complex128, split_untangled_states=False)
    results = []
    for alternative in (False, True):
        loss = Loss()
        discarded_weights = []
        add_angle = loss.add

        def record(value):
            discarded_weights.append(value)
            add_angle(value)

        loss.add = record
        candidate = with_cap(incoming, 32)
        if alternative:
            candidate, _ = regroup(candidate, cols, 32, on_loss=loss.add)
        evolve_branch(candidate, circuit[24:40], loss)
        output_order = [q for group in candidate.groups for q in group]
        # Only here evolve both independent ideal targets: one begins at the
        # common approximate input and the second begins at the true |0...0>.
        perm = [native_order.index(q) for q in output_order]
        initial_ordered = initial.reshape((2,)*20).transpose(perm).ravel()
        target = sim.simulate(circuit[24:40], initial_state=initial_ordered,
                              qubit_order=output_order).final_state_vector
        ideal = sim.simulate(circuit[:40], qubit_order=output_order).final_state_vector
        results.append(dict(choice="switch" if alternative else "stay", full_route_angle=loss.angle,
                            projections=len(discarded_weights), max_discarded_weight=max(discarded_weights),
                            retained_weight_product=float(np.prod(1. - np.asarray(discarded_weights))),
                            from_shared_input=score(target, candidate.a), from_zero=score(ideal, candidate.a)))
    return dict(family=family, seed=SEED if family == "heldout" else None, qubits=20, cap=32,
                first_moment=25, last_moment=40, outputs_scored=1<<20, runs=results, peak_rss_bytes=peak_rss())


def main():
    from strip_window_exact import IDEAL_24_SHA256
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--ideal-24", type=Path)
    p.add_argument("--columns", type=int, choices=(3, 5, 6))
    p.add_argument("--cap", type=int, default=32)
    p.add_argument("--depths", type=int, nargs="+", default=[81])
    p.add_argument("--audit-window", action="store_true", help="measure both routes from the same incoming state at moment 24")
    p.add_argument("--lookahead", action="store_true", help="score only the merged-window, factor-pruned selector")
    p.add_argument("--family", choices=("source", "heldout"), default="source")
    p.add_argument("--worker", choices=("reference", "select", "fixed", "moving-native"), help=argparse.SUPPRESS)
    p.add_argument("--reference", type=Path, help=argparse.SUPPRESS)
    p.add_argument("--digest", help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.audit_window:
        if args.worker:
            result = audit_window(args.source, args.family)
        else:
            cmd = [sys.executable, __file__, str(args.source), "--audit-window", "--worker", "select"]
            rows = [guarded_worker([*cmd, "--family", f], single_thread_env()) for f in ("source", "heldout")]
            result = dict(source_sha256=DIGEST, blas_threads=1, rss_limit_bytes=LIMIT, runs=rows)
    elif args.worker:
        result = worker(args)
    else:
        runs = []
        cols = [args.columns] if args.columns else ([3, 5, 6] if args.family == "source" else [5, 6])
        with tempfile.TemporaryDirectory() as directory:
            for depth in args.depths:
                if not 1 <= depth <= 81:
                    p.error("depth must be between 1 and 81")
                for width in cols:
                    use_archive = (width == 6 and args.family == "source" and depth == 81 and args.ideal_24)
                    ref = args.ideal_24 if use_archive else Path(directory) / f"ideal-{width}-{depth}.npy"
                    cmd = [sys.executable, __file__, str(args.source), "--cap", str(args.cap), "--columns", str(width),
                           "--family", args.family, "--reference", str(ref), "--depths", str(depth)]
                    if args.lookahead:
                        cmd.append("--lookahead")
                    if use_archive:
                        digest = IDEAL_24_SHA256
                    else:
                        digest = guarded_worker([*cmd, "--worker", "reference"], single_thread_env())["sha256"]
                    methods = ["select"] if args.lookahead or (args.family == "source" and depth == 81) else ["fixed", "moving-native", "select"]
                    for method in methods:
                        row = guarded_worker([*cmd, "--worker", method, "--digest", digest], single_thread_env())
                        if row["scoring_peak_rss_bytes"] > LIMIT:
                            raise MemoryError("worker peak above 4 GiB")
                        runs.append(row)
        result = dict(lookahead=args.lookahead, factor_prune=args.lookahead, source_sha256=DIGEST, machine=platform.machine(), blas_threads=1, rss_limit_bytes=LIMIT,
                      heldout_seed=SEED, heldout_rule="shuffle occupied one-wire gates within each moment "
                      "using PCG64([heldout_seed, columns]); preserve every two-wire gate", runs=runs)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
