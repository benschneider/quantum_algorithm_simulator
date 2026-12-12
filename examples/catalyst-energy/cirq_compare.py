"""Independently replay the catalyst's Quantsim gates with Cirq Core 1.7 (complex128).

--columns counts editor columns, including the first two preparation columns.
--stride 1 records every wire at every column. A larger stride still executes
all gates but samples marginals less often. Restrict --max-factor-wires before
running very deep: Cirq stores dense complex tensors within each joined factor.

--factor-budget-bytes stops before a column if its joined factor would require
more bytes for the complex128 target tensor and same-sized available buffer.
These two arrays give a lower bound on memory, excluding all other factors,
metadata, temporaries and process RSS. The check belongs to this driver.
"""
import argparse
from functools import lru_cache
from itertools import islice
import json
import struct
import sys
import tempfile
from pathlib import Path
from time import perf_counter

import cirq
import numpy as np

import full_circuit as compiler

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates/quantsim_core/src/circuits/catalyst_data"
GEOMETRIES = ("ii", "ii_iii")


@lru_cache(maxsize=2048)
def cirq_gate(name, wires, exponent):
    builtins = {"X": cirq.X, "H": cirq.H, "CX": cirq.CNOT}
    if name in builtins:
        gate = builtins[name]
    elif name == "ZPow":
        gate = cirq.ZPowGate(exponent=exponent)
    elif name == "CZPow":
        gate = cirq.CZPowGate(exponent=exponent)
    else:
        raise ValueError(f"unexpected primitive {name}")
    return gate.on(*(cirq.LineQubit(q) for q in wires))


class FactorSimulation:
    def __init__(self, width, max_factor_wires):
        self.qubits = cirq.LineQubit.range(width)
        factors = {q: cirq.StateVectorSimulationState(qubits=[q], dtype=np.complex128)
                   for q in self.qubits}
        factors[None] = cirq.StateVectorSimulationState(qubits=[], dtype=np.complex128)
        self.state = cirq.SimulationProductState(factors, self.qubits, split_untangled_states=True)
        self.max_width = max_factor_wires
        self.peak_width = 1
        self.probabilities = np.zeros(width)
        self.dirty = set()

    def operands(self, op, offset):
        return tuple(self.qubits[q + offset] for q in op["qubits"])

    def factor_widths(self, operands):
        factors = {id(self.state[q]): self.state[q] for q in operands}
        return [len(f.qubits) for f in factors.values()]

    def apply(self, op, offset=0):
        name = op["id"]
        operands = self.operands(op, offset)
        widths = self.factor_widths(operands)
        joined = sum(widths)
        if joined > self.max_width:
            raise ValueError(f"{op} would join {joined} wires, above --max-factor-wires")
        wires = tuple(q.x for q in operands)
        exponent = float(np.float32(op["params"][0])) if op.get("params") else None
        gate = cirq_gate(name, wires, exponent)
        self.state.apply_operation(gate)
        if joined > self.peak_width:
            self.peak_width = joined
            check_factor(self.state[operands[0]], joined)
        # Other wire marginals are invariant under this local unitary.
        self.dirty.update(wires)

    def read(self):
        for index in self.dirty:
            q = self.qubits[index]
            factor = self.state[q]
            axis = factor.qubit_map[q]
            tensor = factor.target_tensor
            selection = (slice(None),) * axis + (1,)
            one = tensor[selection]
            self.probabilities[index] = np.vdot(one, one).real / np.vdot(tensor, tensor).real
        self.dirty.clear()
        return self.probabilities.copy()


def factor_bytes(width):
    return (1 << width) * np.dtype(np.complex128).itemsize * 2


def check_factor(factor, width):
    target = factor.target_tensor
    scratch = factor.available_buffer
    if (target.nbytes != scratch.nbytes or target.nbytes + scratch.nbytes != factor_bytes(width)
            or np.shares_memory(target, scratch)):
        raise ValueError("Cirq factor storage differs from the modeled target and work buffer")


def input_recipe(geometry, input_dir):
    doc = DATA / f"ruthenium_{geometry}_full.qpe.json"
    raw = doc.read_bytes()
    recipe = json.loads(raw)
    if compiler.digest(doc) not in compiler.PUBLISHED_POWERS:
        raise ValueError("unrecognized recipe digest")
    path = input_dir / recipe["source"]["file"]
    if compiler.digest(path) != recipe["source"]["sha256"]:
        raise ValueError(f"integral data mismatch: {path}")
    return path, compiler.Plan(**recipe["plan"])


def archived_columns(paths, width, last, start=1):
    """Read complete 128-column pages from the native session's data and index."""
    with paths[0].open("rb") as data, paths[1].open("rb") as index:
        page_number = (start - 1) // 128
        index.seek(page_number * 16)
        for first in range(1 + page_number * 128, last + 1, 128):
            entry = index.read(16)
            if len(entry) != 16:
                raise ValueError(f"native archive has no committed page for column {first}")
            offset, length = struct.unpack("<QQ", entry)
            data.seek(offset)
            page = data.read(length)
            values = np.frombuffer(page, dtype="<f8", count=width).copy()
            pos = width * 8
            for step in range(first, min(first+128, last+1)):
                size, = struct.unpack_from("<I", page, pos)
                ops = json.loads(page[pos+4:pos+4+size])
                pos += 4+size
                changes, = struct.unpack_from("<I", page, pos)
                pos += 4
                for _ in range(changes):
                    q, value = struct.unpack_from("<Id", page, pos)
                    values[q] = value
                    pos += 12
                if step >= start:
                    yield ops, values


def signature(op, offset=0):
    return (op["id"], tuple(q+offset for q in op["qubits"]),
            tuple(float(np.float32(t)) for t in op.get("params", [])))


def compare_direct(branches, args):
    width = sum(p.wires for _, p in branches)
    sim = FactorSimulation(width, args.max_factor_wires)
    sampled = 0
    special_steps = {s for s in (1, args.columns, *args.sample) if 1 <= s <= args.columns}
    # Allow an extra terminal sample when a join is declined between requested readouts.
    samples = 1 + args.columns // args.stride + sum(s % args.stride != 0 for s in special_steps)
    # Retain at most one marginal row in RAM even for a dense multi-million-column export.
    if args.npz:
        backing = tempfile.TemporaryFile()
        marginals = np.memmap(backing, mode="w+", dtype=np.float64, shape=(samples, width))
        recorded = np.empty(samples, dtype=np.int64)
    # The current native page lives in memory until all 128 rows are complete.
    archived_steps = min(args.columns, args.archive[1].stat().st_size // 16 * 128) if args.archive else 0
    archive = archived_columns(args.archive, width, archived_steps) if archived_steps else None
    checked = 0
    squared_errors = max_error = 0.
    worst = None
    started = last_report = perf_counter()
    streams = []
    for path, p in branches:
        streams.append(compiler.circuit(path, p))

    def sample(step, native, force=False):
        nonlocal checked, squared_errors, max_error, worst, sampled
        if force or step in special_steps or step % args.stride == 0:
            values = sim.read()
            if args.npz:
                recorded[sampled] = step
                marginals[sampled] = values
            sampled += 1
            if native is not None:
                known = np.isfinite(native)
                errors = np.where(known, values - native, 0.)
                checked += int(np.count_nonzero(known))
                squared_errors += float(np.dot(errors, errors))
                wire = int(np.argmax(np.abs(errors)))
                if abs(errors[wire]) > max_error:
                    max_error = float(abs(errors[wire]))
                    worst = [step, wire]

    gates = complete = 0
    native = None
    boundary = None
    for step in range(1, args.columns + 1):
        offset = 0
        authored = []
        # Each column contains disjoint operations. Preflight the two geometry
        # gates before either one updates its state so the last readout is complete.
        column = []
        for stream, (_, p) in zip(streams, branches):
            count = p.electrons if step == 1 else p.bits if step == 2 else 1
            column.extend((next(stream), offset) for _ in range(count))
            offset += p.wires
        rejected = []
        if args.factor_budget_bytes is not None or step > 2:
            for op, offset in column:
                if len(op["qubits"]) == 1 and args.factor_budget_bytes is None:
                    continue
                operands = sim.operands(op, offset)
                sizes = sim.factor_widths(operands)
                joined = sum(sizes)
                size = factor_bytes(joined)
                if (joined > args.max_factor_wires
                        or args.factor_budget_bytes is not None and size > args.factor_budget_bytes):
                    rejected.append(dict(gate=op["id"], wires=[q.x for q in operands],
                                         input_factor_widths=sizes, joined_width=joined,
                                         target_and_buffer_bytes=size))
        if rejected:
            boundary = dict(column=step, gates=rejected, factor_budget_bytes=args.factor_budget_bytes,
                            max_factor_wires=args.max_factor_wires)
            if complete and complete not in special_steps and complete % args.stride != 0:
                sample(complete, native, force=True)
            break
        for op, offset in column:
            if step <= archived_steps:
                authored.append(signature(op, offset))
            sim.apply(op, offset)
        complete = step
        gates += len(column)
        native = None
        if step <= archived_steps:
            native_ops, native = next(archive)
            if authored != [signature(op) for op in native_ops]:
                raise ValueError(f"native gates disagree at column {step}")
        sample(step, native)
        if step % 1024 == 0 and perf_counter() - last_report >= 20:
            last_report = perf_counter()
            print(f"{step} columns, largest factor {sim.peak_width} wires, "
                  f"{last_report-started:.1f} s", file=sys.stderr, flush=True)
    elapsed = perf_counter() - started
    if args.npz:
        np.savez_compressed(args.npz, columns=recorded[:sampled], wire_one=marginals[:sampled])
        del marginals
        backing.close()
    result = dict(columns=complete, requested_columns=args.columns, explicit_gates=gates, sampled_columns=sampled,
                wires=width, peak_factor_wires=sim.peak_width,
                largest_state_tensor_bytes=(1 << sim.peak_width)*16,
                largest_target_and_buffer_bytes=factor_bytes(sim.peak_width), seconds=elapsed)
    if boundary:
        result["first_declined_join"] = boundary
    if archive:
        result["quantsim_archive"] = dict(matched_gate_columns=min(complete, archived_steps),
            matched_known_probabilities=checked, max_absolute_error=max_error,
            rms_error=(squared_errors/checked)**0.5 if checked else None,
            worst_column_wire=worst)
    return result


def check_boundary(path, p, offset, max_wires, archive):
    # Column 1,222,540 ends a complete monomial over filled orbitals. All
    # preceding complete monomials leave the determinant invariant up to a
    # clock phase, which cancels from each conditional occupation probability.
    boundary = 1222540
    stop = 1222658
    gate_offset = boundary - 2
    ops = list(islice(compiler.sweep_from(path, p, 0, gate_offset), stop - boundary))
    selection = [p.bits+4, p.bits+p.orbitals, p.bits+p.orbitals+2]
    report = {}
    for branch in [0, 1]:
        sim = FactorSimulation(p.wires, max_wires)
        for op in compiler.circuit(path, p, [{"operation": "prepare_reference"}]):
            sim.apply(op)
        if branch:
            sim.apply({"id": "X", "qubits": [0]})
        rows = []
        for step, op in enumerate(ops, boundary + 1):
            sim.apply(op)
            if step in (1222569, 1222570, 1222606, 1222607, 1222657, 1222658):
                values = sim.read()[selection]
                rows.append(dict(column=step, wire_one=values.tolist()))
        report[str(branch)] = rows
    wires = [q + offset for q in selection]
    result = dict(checkpoint=boundary, replayed_gates=len(ops), global_wires=wires,
                  clock_branches=report)
    if archive and archive[1].stat().st_size >= (1 + (stop - 1) // 128) * 16:
        expected = {
            a["column"]: 0.5 * (np.asarray(a["wire_one"]) + np.asarray(b["wire_one"]))
            for a, b in zip(report["0"], report["1"])
        }
        errors = []
        for step, (native_ops, readout) in enumerate(archived_columns(archive, 310, stop, boundary+1), boundary+1):
            op, = (g for g in native_ops if offset <= g["qubits"][0] < offset + p.wires)
            if signature(op) != signature(ops[step-boundary-1], offset):
                raise ValueError(f"window gate mismatch at column {step} on geometry offset {offset}")
            if step in expected:
                available = np.isfinite(readout[wires])
                errors.extend(abs(readout[wires][available] - expected[step][available]))
        result["quantsim_archive"] = dict(matched_gates=len(ops), matched_known_probabilities=len(errors),
                                          max_absolute_error=max(errors, default=None))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=ROOT/"target/catalyst-energy")
    parser.add_argument("--columns", type=int, default=4096)
    parser.add_argument("--stride", type=int, default=1)
    parser.add_argument("--sample", nargs="*", type=int, default=[],
                        help="additional one-based columns to read")
    parser.add_argument("--max-factor-wires", type=int, default=20)
    parser.add_argument("--factor-budget-bytes", type=int,
                        help="stop before a factor whose target tensor plus work buffer exceed BYTES")
    parser.add_argument("--npz", type=Path, help="save 'columns' (one-based) and 'wire_one' (q0..q309)")
    parser.add_argument("--archive", type=Path, nargs=2, metavar=("DATA", "INDEX"),
                        help="check actual gate identities and readouts against committed native history pages")
    args = parser.parse_args()
    if min(args.columns, args.stride, args.max_factor_wires) < 1:
        parser.error("columns, stride and factor width must be positive")
    if args.factor_budget_bytes is not None and args.factor_budget_bytes < factor_bytes(1):
        parser.error("even one initial wire needs 64 bytes for target plus work buffer")
    branches = [input_recipe(g, args.input_dir) for g in GEOMETRIES]
    result = dict(cirq=cirq.__version__, dtype="complex128", gate_exponents="float32",
                  direct=compare_direct(branches, args))
    if "first_declined_join" not in result["direct"]:
        offset = 0
        result["occupied_monomial_replay"] = {}
        for g, (path, p) in zip(GEOMETRIES, branches):
            result["occupied_monomial_replay"][g] = check_boundary(path, p, offset, args.max_factor_wires, args.archive)
            offset += p.wires
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
