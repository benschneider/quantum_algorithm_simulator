"""Plan and contract <0…0|U|0…0> for an editor prefix in complex128.

plan writes both variants of the same contraction tree. run executes one of
them in an RSS-monitored subprocess. See README.md for the benchmark commands.
"""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import time

import cotengra as ct
import numpy as np

MIB = 2**20
EDITOR = Path(__file__).resolve().parents[3] / "crates/quantsim_core/circuits/sycamore_sampling_53.json"


def matrix(op):
    gate, params = op["id"], op["params"]
    if gate == "Rz":
        return np.diag(np.exp(1j * np.array([-0.5, 0.5]) * params[0]))
    if gate == "FSim":
        t, p = params
        c, s = math.cos(t), -1j * math.sin(t)
        return np.array([[1, 0, 0, 0], [0, c, s, 0], [0, s, c, 0],
                         [0, 0, 0, np.exp(-1j * p)]])
    if gate == "PhasedXPow":
        phase, power = params
    else:
        phase, power = {"XPow": 0, "YPow": 0.5}[gate], params[0]
    z = np.exp(1j * math.pi * phase)
    e = np.exp(1j * math.pi * power)
    return ((1 + e) * np.eye(2) + (1 - e) * np.array([[0, z.conjugate()], [z, 0]])) / 2


def network(circuit, depth, *, preserve_couplers=False, output_word=0, open_wires=()):
    """Build a closed amplitude or keep selected output bits in ascending wire order."""
    # Absorb diagonal phases and number-preserving fSim at the all-zero bra.
    # Once a wire meets a mixing gate its earlier operations must be retained.
    n = circuit["num_qubits"]
    open_wires = frozenset(open_wires)
    if output_word < 0 or output_word.bit_length() > n or any(w < 0 or w >= n for w in open_wires):
        raise ValueError("Output outside the register")
    # Only fixed zero outputs may use the zero-bra gate reductions below.
    live = set(open_wires) | {w for w in range(n) if output_word >> w & 1}
    kept = []
    scalar = 1 + 0j
    for moment in reversed(circuit["steps"][:depth]):
        for op in reversed(moment):
            wires = op["qubits"]
            if live.isdisjoint(wires):
                if op["id"] == "Rz":
                    scalar *= np.exp(-0.5j * op["params"][0])
                    continue
                if op["id"] == "FSim":
                    continue
            live.update(wires)
            kept.append(op)
    # Fuse single-wire matrices into the next two-wire gate. Fix the input
    # indices to zero and contract the final output bras locally.
    last = [None] * n
    single = [np.eye(2, dtype=complex) for _ in last]
    tensors, inputs = [], []
    labels = itertools.count()
    # A wire segment can absorb its single-wire matrix at either end.
    # (tensor ID, output axis) identifies the upstream end on each wire.
    upstream = [None] * n
    protected = set()
    for op in reversed(kept):
        q = op["qubits"]
        if len(q) == 1:
            single[q[0]] = matrix(op) @ single[q[0]]
            continue
        a, b = q
        block = matrix(op).reshape((2,) * 4)
        if preserve_couplers and all(upstream[w] is not None and upstream[w][0] not in protected
                                     for w in q):
            for w in q:
                idx, axis = upstream[w]
                absorbed = np.tensordot(single[w], tensors[idx], axes=(1, axis))
                tensors[idx] = np.moveaxis(absorbed, 0, axis)
            protected.add(len(tensors))
        else:
            block = np.einsum("abij,ik,jl->abkl", block, single[a], single[b])
        upstream[a], upstream[b] = (len(tensors), 0), (len(tensors), 1)
        old = [last[a], last[b]]
        last[a], last[b] = next(labels), next(labels)
        inputs.append([last[a], last[b], *(i for i in old if i is not None)])
        tensors.append(block[(slice(None), slice(None), *(0 if i is None else slice(None) for i in old))])
        single[a] = np.eye(2)
        single[b] = np.eye(2)
    for wire, (label, mat) in enumerate(zip(last, single)):
        bit = (output_word >> wire) & 1
        if wire in open_wires:
            inputs.append([next(labels)] if label is None else [next(labels), label])
            tensors.append(mat[:, 0] if label is None else mat)
        elif label is None:
            scalar *= mat[bit, 0]
        else:
            inputs.append([label])
            tensors.append(mat[bit])
    return inputs or [[]], tensors or [np.array(1 + 0j)], scalar


def dimensions(inputs):
    return {i: 2 for term in inputs for i in term}


def tree_info(tree):
    return dict(slices=tree.nslices, peak_live_bytes=16 * int(tree.peak_size()),
                largest_bytes=16 * int(tree.max_size()), operations=int(tree.contraction_cost()))


def make_plan(args, source, inputs):
    start = time.perf_counter()
    opt = ct.HyperOptimizer(methods=["kahypar", "greedy"], max_repeats=args.trials,
                            parallel=False, optlib="random", seed=args.seed, minimize=args.minimize,
                            on_trial_error="raise")
    if len(inputs) == 1:
        tree = ct.ContractionTree.from_path(inputs, [], dimensions(inputs), path=[])
    else:
        tree = opt.search(inputs, [], dimensions(inputs))
    common_s = time.perf_counter() - start
    slicing_start = time.perf_counter()
    # Leave room for Python, tensor permutations and BLAS workspace. Verify
    # observed RSS separately at runtime. Force two slices for shallow controls.
    tensor_budget = (args.cap_mib * MIB - 96 * MIB) // 3
    sliced = tree.slice(target_slices=2, seed=31) if dimensions(inputs) else tree
    while tree_info(sliced)["peak_live_bytes"] > tensor_budget:
        sliced = sliced.slice(target_slices=2, seed=31)
    info = dict(depth=args.depth, search=args.minimize, trials=args.trials, seed=args.seed, sha256=hashlib.sha256(source).hexdigest(), cap_mib=args.cap_mib,
                path=tree.get_ssa_path(), sliced_indices=list(sliced.sliced_inds),
                plan_s=common_s, slice_plan_s=time.perf_counter() - slicing_start,
                unsliced=tree_info(tree), sliced=tree_info(sliced))
    info["planner_peak_mib"] = peak_rss_mib()
    args.plan.write_text(json.dumps(info) + "\n")
    print(json.dumps({k: v for k, v in info.items() if k != "path"}), flush=True)


def peak_rss_mib():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / (MIB if sys.platform == "darwin" else 1024)


def worker(args, plan, inputs, arrays, scalar):
    inputs = [[ct.get_symbol(i) for i in term] for term in inputs]
    tree = ct.ContractionTree.from_path(inputs, "", dimensions(inputs), ssa_path=plan["path"])
    if args.variant == "sliced":
        for index in plan["sliced_indices"]:
            tree.remove_ind_(ct.get_symbol(index))
    assert tree_info(tree) == plan[args.variant]
    start = time.perf_counter()
    parts = []
    for i in range(tree.nslices):
        parts.append(complex(tree.contract_slice(arrays, i, backend="numpy", autojit=False)))
        if i == 0:
            print(json.dumps(dict(first_slice_s=time.perf_counter() - start)), flush=True)
    amp = scalar * complex(math.fsum(x.real for x in parts), math.fsum(x.imag for x in parts))
    peak = peak_rss_mib()
    status = "complete" if peak <= plan["cap_mib"] else "rss_limit"
    print(json.dumps(dict(status=status, amplitude=[amp.real, amp.imag],
                          contraction_s=time.perf_counter() - start,
                          process_peak_mib=peak)), flush=True)


def run(args, plan):
    import psutil
    cap = plan["cap_mib"] * MIB
    info = plan[args.variant]
    if info["peak_live_bytes"] > cap:
        print(json.dumps(dict(depth=plan["depth"], variant=args.variant, status="over_cap_before_allocation", **info)))
        return
    cmd = [sys.executable, __file__, "worker", str(args.plan), "--variant", args.variant]
    start = time.perf_counter()
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
        child = psutil.Process(proc.pid)
        sampled_peak = 0
        reason = None
        while proc.poll() is None:
            try:
                sampled_peak = max(sampled_peak, child.memory_info().rss)
            except psutil.NoSuchProcess:
                break
            if sampled_peak > cap or time.perf_counter() - start > args.seconds:
                reason = "rss_limit" if sampled_peak > cap else "time_limit"
                proc.kill()
                break
            time.sleep(0.01)
        output = proc.communicate()[0]
        record = dict(depth=plan["depth"], variant=args.variant, status=reason, **info)
        for line in output.splitlines():
            record.update(json.loads(line))
        record.update(wall_s=time.perf_counter() - start, sampled_peak_mib=sampled_peak / MIB)
        if not reason and proc.returncode:
            raise RuntimeError(f"Worker exited with status {proc.returncode}")
        print(json.dumps(record), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["plan", "run", "worker"])
    parser.add_argument("plan", type=Path)
    parser.add_argument("--depth", type=int, choices=range(1, 82), default=44)
    parser.add_argument("--cap-mib", type=int, default=1024)
    parser.add_argument("--minimize", choices=["size", "flops"], default="flops")
    parser.add_argument("--seed", type=int, default=41)
    parser.add_argument("--trials", type=int, default=24)
    parser.add_argument("--seconds", type=float, default=180)
    parser.add_argument("--variant", choices=["unsliced", "sliced"], default="sliced")
    args = parser.parse_args()
    if args.cap_mib <= 96:
        parser.error("The contraction memory budget must exceed the runtime reserve of 96 MiB")
    if args.action == "run":
        run(args, json.loads(args.plan.read_text()))
        return
    source = EDITOR.read_bytes()
    circuit = json.loads(source)
    if args.action == "plan":
        inputs, _, _ = network(circuit, args.depth)
        make_plan(args, source, inputs)
    else:
        plan = json.loads(args.plan.read_text())
        if hashlib.sha256(source).hexdigest() != plan["sha256"]:
            raise ValueError("Circuit changed after planning")
        worker(args, plan, *network(circuit, plan["depth"]))


if __name__ == "__main__":
    main()
