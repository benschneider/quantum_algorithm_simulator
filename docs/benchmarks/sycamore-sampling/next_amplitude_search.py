"""Refine a saved Sycamore single-amplitude tree after each binary index cut.

Usage: python next_amplitude_search.py 45. Requires the dependencies from
amplitude_slicing.py plus psutil. Run separately at 44 and 45.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time


HERE = Path(__file__).resolve().parent
CIRCUIT = HERE.parents[2] / "crates/quantsim_core/circuits/sycamore_sampling_53.json"
MIB = 1 << 20


def worker(step, action, planfile, timeout, starts, source_path):
    import cotengra as ct
    from amplitude_slicing import dimensions, network, peak_rss_mib, tree_info

    source = CIRCUIT.read_bytes()
    circuit = json.loads(source)
    inputs, arrays, scalar = network(circuit, step)
    if action == "contract" and step == 45:
        import numpy as np
        for depth in range(46, 49):
            later_inputs, later_arrays, factor = network(circuit, depth)
            assert inputs == later_inputs
            assert all(np.array_equal(a, b) for a, b in zip(arrays, later_arrays, strict=True))
            print(json.dumps(dict(depth=depth, identical_network=True,
                                  relative_phase=[(factor / scalar).real, (factor / scalar).imag])), flush=True)
    inputs = [[ct.get_symbol(i) for i in term] for term in inputs]
    saved_name = {44: "step44-flops-plan.json", 45: "step45-4g-plan.json"}.get(step)
    old = None
    if saved_name:
        old = json.loads((HERE / saved_name).read_text())
        assert old["sha256"] == hashlib.sha256(source).hexdigest()
    dims = dimensions(inputs)

    def unpack(path, cuts):
        tree = ct.ContractionTree.from_path(inputs, "", dims, ssa_path=path)
        for index in cuts:
            tree.remove_ind_(index)
        return tree

    if action == "plan":
        best = None

        def save(tree, label):
            nonlocal best
            info = tree_info(tree)
            if info["peak_live_bytes"] <= 1280 * MIB and (best is None or info["operations"] < best):
                best = info["operations"]
                tmp = planfile.with_suffix(".tmp")
                tmp.write_text(json.dumps(dict(path=tree.get_ssa_path(), cuts=list(tree.sliced_inds))) + "\n")
                tmp.replace(planfile)
                print(json.dumps(dict(candidate=label, **info)), flush=True)

        if planfile.exists():
            previous = json.loads(planfile.read_text())
            save(unpack(previous["path"], previous["cuts"]), "previous")
        if old:
            original = unpack(old["path"], [ct.get_symbol(i) for i in old["sliced_indices"]])
            assert tree_info(original) == old["sliced"]
            print(json.dumps({"saved": tree_info(original)}), flush=True)
            save(original, "saved")
        seeds = starts or ([347, 139] if step == 44 else [347, 139, 709, 209, 41, 71])
        for seed in seeds:
            if old and seed in (347, 139):
                tree = unpack(old["path"], [])
            else:
                optimizer = ct.HyperOptimizer(methods=["kahypar"], max_repeats=12,
                    parallel=False, optlib="random", seed=seed, minimize="flops",
                    on_trial_error="raise")
                tree = optimizer.search(inputs, "", dims)
            for stage in range(20):
                tree.subtree_reconfigure_(subtree_size=8, maxiter=40, seed=seed + stage)
                save(tree, f"seed{seed}-stage{stage}")
                if tree.peak_size() * 16 < 96 * MIB:
                    break
                tree.slice_(target_slices=2, max_repeats=8, seed=seed + stage)
    else:
        plan = json.loads(planfile.read_text())
        tree = unpack(plan["path"], plan["cuts"])
        info = tree_info(tree)
        assert info["peak_live_bytes"] < 1281 * MIB
        if source_path:
            import numpy as np
            from next_amplitude_cirq import source_tensors
            if step != 45:
                raise ValueError("The independent circuit constructor expects the mixing boundary at step 45")
            raw_inputs, ref_arrays, phases = source_tensors(source_path)
            assert inputs == [[ct.get_symbol(i) for i in term] for term in raw_inputs]
            error = max(np.max(np.abs(a - b)) for a, b in zip(arrays, ref_arrays, strict=True))
            assert error < 1e-12 and scalar == 1
            for depth, phase in enumerate(phases, 46):
                actual = network(circuit, depth)[2]
                assert abs(actual - phase) < 1e-12
            print(json.dumps(dict(cirq_relative_phases=[[p.real, p.imag] for p in phases])), flush=True)
            arrays = ref_arrays
            print(json.dumps(dict(cirq_tensor_count=len(arrays), max_tensor_error=error)), flush=True)
        plan_digest = hashlib.sha256(planfile.read_bytes()).hexdigest()
        print(json.dumps(dict(numerical_tree=info, tree_sha256=plan_digest,
                              modeled_intermediate_write_bytes=16 * int(tree.total_write()))), flush=True)
        begin = time.perf_counter()
        parts = []
        for i in range(tree.nslices):
            parts.append(complex(tree.contract_slice(arrays, i, backend="numpy", autojit=False)))
            elapsed = time.perf_counter() - begin
            if i in {0, tree.nslices // 2, tree.nslices - 1}:
                print(json.dumps(dict(slice=i, part=[parts[-1].real, parts[-1].imag])), flush=True)
            if i == 0:
                print(json.dumps(dict(first_slice_s=elapsed, extrapolated_s=elapsed * tree.nslices,
                                      peak_mib=peak_rss_mib())), flush=True)
                if peak_rss_mib() > 4096:
                    raise MemoryError("The first contraction slice exceeded the 4 GiB RSS cap")
                if elapsed * tree.nslices > timeout - 5:
                    print(json.dumps(dict(status="pilot_only")), flush=True)
                    return
        amp = scalar * complex(math.fsum(x.real for x in parts), math.fsum(x.imag for x in parts))
        result = dict(status="complete", contraction_s=elapsed, peak_mib=peak_rss_mib(),
                      real=amp.real, imag=amp.imag)
        if result["peak_mib"] > 4096:
            raise MemoryError("Contraction exceeded the 4 GiB RSS cap")
        with (HERE / "amplitude_reference.csv").open() as ref:
            for row in csv.DictReader(ref):
                if int(row["step"]) == step and row["cirq_quimb_real"]:
                    expected = complex(float(row["cirq_quimb_real"]), float(row["cirq_quimb_imag"]))
                    result["relative_error_vs_cirq_quimb"] = abs(amp - expected) / abs(expected)
                    assert result["relative_error_vs_cirq_quimb"] <= 5e-12
        print(json.dumps(result), flush=True)


def guarded(step, action, planfile, seconds, starts, source=None):
    import psutil
    env = os.environ.copy()
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
        env[key] = "1"
    start = time.monotonic()
    peak = 0
    with tempfile.NamedTemporaryFile(mode="w") as log, open(log.name) as reader:
        cmd = [sys.executable, __file__, str(step), "--action", action, "--planfile", str(planfile),
               "--timeout", str(seconds), "--starts", *map(str, starts)]
        if source:
            cmd.extend(["--source", str(source)])
        proc = subprocess.Popen(cmd, env=env, stdout=log)
        monitor = psutil.Process(proc.pid)
        stopped = None
        while proc.poll() is None:
            try:
                peak = max(peak, monitor.memory_info().rss)
            except psutil.NoSuchProcess:
                break
            for line in reader:
                print(line.strip(), flush=True)
            if peak >= 4096 * MIB:
                stopped = "rss_limit"
            elif time.monotonic() - start > seconds:
                stopped = "time_limit"
            if stopped:
                proc.kill()
                break
            time.sleep(0.02)
        proc.wait()
        for line in reader:
            print(line.strip(), flush=True)
    print(json.dumps(dict(action=action, returncode=proc.returncode, wall_s=time.monotonic() - start,
                          observed_rss_mib=peak / MIB, stop_reason=stopped)), flush=True)
    if proc.returncode and not (action == "plan" and stopped == "time_limit" and planfile.exists()):
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", type=int, choices=[44, 45, 49])
    parser.add_argument("--action", choices=["plan", "contract"])
    parser.add_argument("--source", type=Path, help="use published Cirq matrices for a step-45 numerical cross-check")
    parser.add_argument("--planfile", type=Path)
    parser.add_argument("--timeout", type=int, default=120, help="numerical wall budget in seconds")
    parser.add_argument("--starts", type=int, nargs="*", default=[])
    parser.add_argument("--only-plan", action="store_true")
    parser.add_argument("--resume", action="store_true", help="contract a saved plan")
    args = parser.parse_args()
    if (args.action or args.resume) and not args.planfile:
        parser.error("replaying a tree requires --planfile")
    if args.timeout <= 5:
        parser.error("--timeout must allow more than the 5-second process margin")
    if args.action:
        worker(args.step, args.action, args.planfile, args.timeout, args.starts, args.source)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            plan = args.planfile or Path(tmp) / "best.json"
            if not args.resume:
                guarded(args.step, "plan", plan, 90, args.starts)
            if not args.only_plan:
                guarded(args.step, "contract", plan, args.timeout, args.starts, args.source)
