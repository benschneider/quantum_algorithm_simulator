"""Stream a logical QPE circuit for a real, symmetry-packed spatial FCIDUMP.

No diagonalization, manufactured oracle or integral truncation. The gate order is
the file order, followed by sorted symmetry images and alpha/beta spin. This is
a first-order product formula. The original paper uses optimized qubitization.

Each clock bit controls one power of exp(+i t (H - Ecore)). Interpret outcome
k as a signed two's-complement integer, yielding Ecore + 2*pi*k/(2^bits*t)
in Hartree. --precision budgets half the target for one phase bin and half
for product-formula eigenphase bias. State preparation, repeated sampling,
logical rotation synthesis, and error correction require additional resources.
The first occupied orbitals specify the trial determinant. Its overlap with the
target state controls the chance of observing that energy. A rigorous ground
energy certificate also requires independent evidence identifying the ground state.
"""

import argparse
from dataclasses import asdict, dataclass
import hashlib
from itertools import islice, product, zip_longest
import json
from math import asin, ceil, isfinite, log2, pi, sin
from pathlib import Path
import re
import sys


def header(file):
    lines = []
    for line in file:
        lines.append(line.upper())
        if "&END" in lines[-1] or "/" in lines[-1]:
            break
    text = "".join(lines)
    return tuple(
        int(re.search(rf"\b{key}\s*=\s*(-?\d+)", text)[1])
        for key in ("NORB", "NELEC", "MS2")
    )


def integrals(file):
    for line in file:
        if line.strip():
            value, *indices = line.split()
            if len(indices) != 4:
                raise ValueError(f"invalid integral record {line!r}")
            yield float(value.replace("D", "E")), tuple(map(int, indices))


def pairs(i, j):
    return {(i, j), (j, i)}


def images(i, j, k, last):
    if k == 0:
        yield from sorted(pairs(i, j))
    else:
        yield from sorted(
            {
                a + b
                for x, y in product(pairs(i, j), pairs(k, last))
                for a, b in ((x, y), (y, x))
            }
        )


def jw_real(operators):
    """Hermitian part of a ladder monomial as real (x-mask, z-mask, coeff)."""
    # All resulting words share x and have even Y count after taking the real
    # part, so they commute. Their completed rotation preserves particle count
    # exactly for each number-conserving fermion monomial.
    # Internally store X^x Z^z, so creation is X(I+Z)/2 times the JW string.
    words = {(0, 0): 1.0}
    for orbital, create in operators:
        bit = 1 << orbital
        string = bit - 1
        new_words = {}
        for (x, z), value in words.items():
            signed = -0.5 * value if z & bit else 0.5 * value
            for extra, a in ((0, signed), (bit, signed if create else -signed)):
                key = (x ^ bit, z ^ string ^ extra)
                new_words[key] = new_words.get(key, 0.0) + a
        words = new_words
    for (x, z), value in words.items():
        y_count = (x & z).bit_count()
        if value and y_count % 2 == 0:
            yield x, z, value * (-1 if y_count % 4 == 2 else 1)


def paulis(path):
    with path.open() as file:
        n, _, _ = header(file)
        for value, indices in integrals(file):
            if not value or indices == (0, 0, 0, 0):
                continue
            yield from integral_paulis(n, value, indices)


def integral_paulis(n, value, indices):
    for row in images(*indices):
        for s in range(2):
            p, q = (i - 1 + s * n for i in row[:2])
            if len(row) == 2:
                for x, z, weight in jw_real(((p, True), (q, False))):
                    yield x, z, value * weight
                continue
            for spin in range(2):
                r, a = (i - 1 + spin * n for i in row[2:])
                if p == r or q == a:
                    continue
                # (pq|ra) a†_p a†_r a_a a_q / 2.
                ops = ((p, True), (r, True), (a, False), (q, False))
                for x, z, weight in jw_real(ops):
                    yield x, z, 0.5 * value * weight


@dataclass
class Plan:
    orbitals: int
    electrons: int
    ms2: int
    constant: float
    coefficient_bound: float
    bits: int
    slices: int
    time: float

    @property
    def wires(self):
        return self.bits + 2 * self.orbitals


def plan(path, epsilon, bits=None, slices=None):
    with path.open() as file:
        n, e, ms2 = header(file)
        if (e + ms2) % 2 or min(e + ms2, e - ms2) < 0 or e + abs(ms2) > 2 * n:
            raise ValueError("inconsistent electron and spin counts")
        constant = None
        bound = 0.0
        for value, (i, j, k, last) in integrals(file):
            if not isfinite(value):
                raise ValueError("nonfinite integral")
            if i == j == k == last == 0:
                if constant is not None:
                    raise ValueError("repeated energy constant")
                constant = value
            elif 1 <= min(i, j) <= max(i, j) <= n and (
                k == last == 0 or 1 <= min(k, last) <= max(k, last) <= n
            ):
                # One-body has two spin images. Two-body has four with weight 1/2.
                copies = 1 if i == j else 2
                if k:
                    copies *= 1 if k == last else 2
                    copies *= 1 if {i, j} == {k, last} else 2
                bound += abs(value) * (2 * copies)
            else:
                raise ValueError(f"unexpected indices {(i, j, k, last)}")
    if constant is None or bound <= 0:
        raise ValueError("expected an active Hamiltonian and its constant")
    # Leave a quarter turn to the branch cut at either end.
    time = pi / (2 * bound)
    bits = bits or max(1, ceil(log2(4 * pi / (time * epsilon))))
    # ||U - U_r|| <= (time * bound)^2 / (2r) by pairwise commutator bounds.
    # Bound eigenphase error by 2 asin(||U - U_r||/2).
    slices = slices or max(
        1, ceil((time * bound) ** 2 / (4 * sin(min(pi / 4, epsilon * time / 4))))
    )
    return Plan(n, e, ms2, constant, bound, bits, slices, time)


def gate(name, *wires, angle=None):
    item = {"id": name, "qubits": wires}
    if angle is not None:
        item["params"] = [angle]
    return item


def controlled_word(control, offset, x, z, angle):
    """Implement controlled exp(+i angle P), including its conditional phase."""
    yield gate("ZPow", control, angle=angle / pi)
    if not (x | z):
        return
    support = [q for q in range((x | z).bit_length()) if (x | z) >> q & 1]
    for q in support:
        if x >> q & 1:
            if z >> q & 1:
                yield gate("ZPow", offset + q, angle=-0.5)
            yield gate("H", offset + q)
    pivot = offset + support[-1]
    for q in support[:-1]:
        yield gate("CX", offset + q, pivot)
    yield gate("CZPow", control, pivot, angle=-2 * angle / pi)
    for q in reversed(support[:-1]):
        yield gate("CX", offset + q, pivot)
    for q in reversed(support):
        if x >> q & 1:
            yield gate("H", offset + q)
            if z >> q & 1:
                yield gate("ZPow", offset + q, angle=0.5)


RECIPE_FORMAT = "quantsim.fcidump-qpe.v1"
PAIR_FORMAT = "quantsim.qpe-energy-difference.v1"


def stages(p):
    """Version 1 uses q0 as the least significant clock bit and alpha orbitals first."""
    return [
        {"operation": "prepare_reference"},
        {"operation": "prepare_clock"},
        *(
            {
                "operation": "controlled_evolution",
                "control": control,
                "sweeps": p.slices * (1 << control),
            }
            for control in range(p.bits)
        ),
        {"operation": "inverse_qft"},
        {"operation": "measure_clock"},
    ]


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def read_recipe(recipe_path, input_dir, recipe=None):
    """Bind a complete program to its FCIDUMP before generating any gates."""
    if recipe is None:
        recipe = json.loads(recipe_path.read_text())
    if (
        recipe["format"] != RECIPE_FORMAT
        or recipe["decoder"] != "signed_clock_plus_core"
    ):
        raise ValueError("unsupported QPE program or clock decoder")
    filename = recipe["source"]["file"]
    if Path(filename).name != filename:
        raise ValueError("expected an FCIDUMP filename in the input directory")
    path = input_dir / filename
    if digest(path) != recipe["source"]["sha256"]:
        raise ValueError(f"FCIDUMP SHA-256 mismatch: {path}")
    precision = recipe["precision_Ha"]
    if not isfinite(precision) or precision <= 0:
        raise ValueError("expected positive finite precision_Ha")
    p = plan(path, precision)
    if recipe["plan"] != asdict(p):
        raise ValueError(
            "declared timing, registers or Hamiltonian constants disagree with the FCIDUMP"
        )
    if recipe["stages"] != stages(p):
        raise ValueError("incomplete or inconsistent QPE stages")
    return path, p, recipe["stages"]


def decode(p, outcome):
    size = 1 << p.bits
    if not 0 <= outcome < size:
        raise ValueError(f"expected an unsigned {p.bits}-bit counting outcome")
    signed = outcome if outcome < size // 2 else outcome - size
    return p.constant + 2 * pi * signed / (size * p.time)


# Keyed by the digest of the entire individual recipe, including its FCIDUMP
# hash and validated plan. Counts are reproduced by count_gates.py.
PUBLISHED_POWERS = {
    "fb6bb6212eb222f56195347c6f433940680b957455f9503997ee9bf92a449b93": ("ruthenium_ii_full.qpe.json", 37_667_140_612),
    "dac4e5872b1931884e19adf797c1a509934ee25c1a5a7e7cd3ac717bd6d46399": ("ruthenium_ii_iii_full.qpe.json", 47_352_660_888),
}


def sweep_from(path, p, control, offset):
    from count_gates import integral_gate_cost

    with path.open() as source:
        n, _, _ = header(source)
        for value, indices in integrals(source):
            if not value or not indices[0]:
                continue
            if offset:
                size, _ = integral_gate_cost(n, indices)
                if offset >= size:
                    offset -= size
                    continue
            for x, z, coeff in integral_paulis(n, value, indices):
                ops = controlled_word(control, p.bits, x, z, coeff * p.time / p.slices)
                for op in ops:
                    if offset:
                        offset -= 1
                    else:
                        yield op


def power_window(path, p, sweep_size, control, start, count):
    """Read a bounded range without replaying the preceding sweeps."""
    if not 0 <= control < p.bits or count < 1 or start < 0:
        raise ValueError("expected a clock control in range, nonnegative start and positive count")
    if start + count > sweep_size * p.slices * (1 << control):
        raise ValueError("gate range exceeds the specified power")
    offset = start % sweep_size
    while count:
        width = min(count, sweep_size - offset)
        emitted = 0
        for op in islice(sweep_from(path, p, control, offset), width):
            emitted += 1
            yield op
        if emitted != width:
            raise ValueError("primitive stream ended before the certified sweep boundary")
        count -= emitted
        offset = 0


def write_power_stream(output, gates, page_size=2048):
    """One bounded array of native gates per line, keeping the same FCIDUMP cursor."""
    while page := list(islice(gates, page_size)):
        output.write(json.dumps(page, separators=(",", ":")) + "\n")
        output.flush()


def read_power_window(recipe_path, input_dir, control, start, count):
    raw = recipe_path.read_bytes()
    pinned = PUBLISHED_POWERS.get(hashlib.sha256(raw).hexdigest())
    if pinned is None or recipe_path.name != pinned[0]:
        raise ValueError("power windows require a pinned individual ruthenium QPE recipe")
    recipe = json.loads(raw)
    path = input_dir / recipe["source"]["file"]
    if not path.is_file():
        raise ValueError(f"Missing {path}. Fetch the molecular inputs with examples/catalyst-energy/fetch.py.")
    if digest(path) != recipe["source"]["sha256"]:
        raise ValueError(f"FCIDUMP SHA-256 mismatch: {path}")
    return power_window(path, Plan(**recipe["plan"]), pinned[1], control, start, count)


def circuit(path, p, program=None):
    """Lower a complete v1 program to native simulator gates in execution order."""
    for stage in stages(p) if program is None else program:
        operation = stage["operation"]
        if operation == "prepare_reference":
            for spin, population in enumerate(
                ((p.electrons + p.ms2) // 2, (p.electrons - p.ms2) // 2)
            ):
                for q in range(population):
                    yield gate("X", p.bits + spin * p.orbitals + q)
        elif operation == "prepare_clock":
            for q in range(p.bits):
                yield gate("H", q)
        elif operation == "controlled_evolution":
            for _ in range(stage["sweeps"]):
                for x, z, coeff in paulis(path):
                    yield from controlled_word(
                        stage["control"], p.bits, x, z, coeff * p.time / p.slices
                    )
        elif operation == "inverse_qft":
            for low in range(p.bits // 2):
                yield gate("SWAP", low, p.bits - low - 1)
            for q in range(p.bits):
                for low in range(q):
                    yield gate("CZPow", low, q, angle=-(2.0 ** (low - q)))
                yield gate("H", q)
        elif operation != "measure_clock":
            raise ValueError(f"unknown circuit operation {operation}")
        # The simulator's ancilla-register readout performs the final Z measurement.


def editor_prefix(path, p, count, program=None):
    """Group only the disjoint preparation gates into shared editor columns."""
    ops = iter(islice(circuit(path, p, program), count))
    steps, sections = [], []

    def section(label, description, columns):
        start = len(steps) + 1
        steps.extend(column for column in columns if column)
        if len(steps) >= start:
            sections.append(
                dict(start=start, end=len(steps), label=label, description=description)
            )

    section(
        "Prepare reference determinant",
        "Occupy the first orbitals of each spin block.",
        [list(islice(ops, p.electrons))],
    )
    section(
        "Prepare phase register",
        "Each clock wire controls a different evolution time.",
        [list(islice(ops, p.bits))],
    )
    section(
        "Molecular evolution prefix",
        f"First controlled Pauli rotations from {path.name}. "
        "The energy readout requires all powers and the final inverse Fourier transform.",
        ([op] for op in ops),
    )
    return dict(
        num_qubits=p.wires,
        qubit_roles=["ancilla"] * p.bits + ["data"] * (2 * p.orbitals),
        sections=sections,
        steps=steps,
    )


def stream_json(file, roles, gates):
    """Stream one primitive per column without retaining a complete schedule."""
    file.write(
        '{"num_qubits":%d,"qubit_roles":%s,"steps":[' % (len(roles), json.dumps(roles))
    )
    for i, op in enumerate(gates):
        if i:
            file.write(",\n")
        json.dump([op], file, separators=(",", ":"))
    file.write("]}\n")


def export(file, path, p, program=None):
    roles = ["ancilla"] * p.bits + ["data"] * (p.wires - p.bits)
    stream_json(file, roles, circuit(path, p, program))


@dataclass
class Branch:
    role: str
    wire_offset: int
    path: Path
    plan: Plan
    program: list


def read_pair(document, input_dir, recipe):
    if (
        recipe["format"] != PAIR_FORMAT
        or recipe["schedule"] != "round_robin_primitives"
        or recipe["decoder"] != "transition_minus_intermediate_Ha"
    ):
        raise ValueError("unsupported molecular energy-difference circuit")
    components = recipe["components"]
    if [c["role"] for c in components] != ["intermediate", "transition_state"]:
        raise ValueError("expected intermediate then transition-state QPE components")
    branches = []
    offset = 0
    precision = 0.0
    for component in components:
        file = component["file"]
        if Path(file).name != file or component["wire_offset"] != offset:
            raise ValueError(
                "invalid component filename or noncontiguous register allocation"
            )
        descriptor = document.parent / file
        if digest(descriptor) != component["sha256"]:
            raise ValueError(f"QPE component SHA-256 mismatch: {descriptor}")
        child = json.loads(descriptor.read_text())
        path, p, program = read_recipe(descriptor, input_dir, child)
        branches.append(Branch(component["role"], offset, path, p, program))
        offset += p.wires
        precision += child["precision_Ha"]
    if offset != recipe["wires"] or precision != recipe["precision_Ha"]:
        raise ValueError("pair width or precision disagrees with its components")
    return branches


def pair_roles(branches):
    roles = []
    for branch in branches:
        p = branch.plan
        roles.extend(["ancilla"] * p.bits + ["data"] * (p.wires - p.bits))
    return roles


def pair_circuit(branches):
    # The two unitaries act on disjoint registers. Round robin makes both
    # calculations visible in a bounded prefix and preserves each branch's order.
    streams = [circuit(b.path, b.plan, b.program) for b in branches]
    for column in zip_longest(*streams):
        for branch, op in zip(branches, column):
            if op is not None:
                yield {**op, "qubits": [branch.wire_offset + q for q in op["qubits"]]}


def pair_decode(branches, outcomes):
    if len(outcomes) != 2:
        raise ValueError("pass two clock outcomes: intermediate, then transition state")
    initial, transition = (decode(b.plan, k) for b, k in zip(branches, outcomes))
    return dict(
        intermediate_Ha=initial,
        transition_state_Ha=transition,
        electronic_barrier_Ha=transition - initial,
    )


def run_pair(args, recipe):
    branches = read_pair(args.input, args.input_dir, recipe)
    roles = pair_roles(branches)
    ops = pair_circuit(branches)
    if args.emit_json:
        stream_json(sys.stdout, roles, ops)
        return
    if args.decode is not None:
        result = pair_decode(branches, args.decode)
    elif args.editor_prefix:
        result = dict(
            num_qubits=len(roles),
            qubit_roles=roles,
            steps=[[op] for op in islice(ops, args.editor_prefix)],
        )
    else:
        children = [
            dict(
                role=b.role,
                wire_offset=b.wire_offset,
                clock_bits=b.plan.bits,
                source=b.path.name,
                plan=asdict(b.plan),
                stages=b.program,
            )
            for b in branches
        ]
        result = {
            **recipe,
            "verified_subprograms": children,
            "gates": list(islice(ops, args.preview)),
        }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input", type=Path, help="FCIDUMP or complete .qpe.json program"
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path("target/catalyst-energy"),
        help="directory of FCIDUMPs for .qpe.json programs",
    )
    parser.add_argument(
        "--precision",
        type=float,
        default=None,
        help="single-energy target in Hartree",
    )
    parser.add_argument("--bits", type=int, help="override phase bits")
    parser.add_argument(
        "--slices", type=int, help="override Trotter slices in the base evolution"
    )
    parser.add_argument(
        "--preview", type=int, default=0, help="show first N primitive gates"
    )
    output = parser.add_mutually_exclusive_group()
    output.add_argument(
        "--power-window",
        type=int, nargs=3, metavar=("CONTROL", "START", "COUNT"),
        help="emit COUNT primitive gates starting at zero-based START within a pinned power",
    )
    output.add_argument(
        "--power-stream",
        type=int, nargs=3, metavar=("CONTROL", "START", "COUNT"),
        help="stream a verified power range as successive 2048-gate JSON arrays",
    )
    output.add_argument(
        "--editor-prefix",
        type=int,
        help="emit a runnable prefix of N gates as circuit JSON",
    )
    output.add_argument(
        "--emit-json", action="store_true", help="stream the entire circuit on stdout"
    )
    output.add_argument(
        "--decode",
        type=int,
        metavar="BIN",
        nargs="+",
        help="decode one unsigned decimal clock outcome per component in circuit order",
    )
    args = parser.parse_args()
    if (
        (
            args.precision is not None
            and (not isfinite(args.precision) or args.precision <= 0)
        )
        or args.preview < 0
        or (args.editor_prefix is not None and args.editor_prefix < 1)
        or any(v is not None and v < 1 for v in (args.bits, args.slices))
    ):
        parser.error(
            "precision, bits and slices must be positive, and preview nonnegative"
        )
    program = None
    if args.input.suffix == ".json":
        if any(v is not None for v in (args.bits, args.slices, args.precision)):
            parser.error(
                "a complete QPE program specifies its own clock, precision and slices"
            )
        try:
            if args.power_stream is not None:
                gates = read_power_window(args.input, args.input_dir, *args.power_stream)
                try:
                    write_power_stream(sys.stdout, gates)
                except BrokenPipeError:
                    # The editor closed the pipe after pausing the run.
                    sys.exit(0)
                sys.exit(0)
            if args.power_window is not None:
                gates = read_power_window(args.input, args.input_dir, *args.power_window)
                first = next(gates)  # Validate the range before beginning stdout.
                sys.stdout.write("[" + json.dumps(first, separators=(",", ":")))
                for op in gates:
                    sys.stdout.write("," + json.dumps(op, separators=(",", ":")))
                sys.stdout.write("]\n")
                sys.exit(0)
            recipe = json.loads(args.input.read_text())
            if recipe["format"] == PAIR_FORMAT:
                run_pair(args, recipe)
                sys.exit(0)
            path, p, program = read_recipe(args.input, args.input_dir, recipe)
        except (OSError, ValueError, KeyError, TypeError) as exc:
            parser.error(str(exc))
    else:
        if args.power_window is not None or args.power_stream is not None:
            parser.error("power windows require a pinned individual ruthenium QPE recipe")
        path = args.input
        p = plan(path, args.precision or 0.0005, args.bits, args.slices)
    if args.editor_prefix:
        print(
            json.dumps(
                editor_prefix(path, p, args.editor_prefix, program), ensure_ascii=False
            )
        )
    elif args.emit_json:
        export(sys.stdout, path, p, program)
    elif args.decode is not None:
        try:
            if len(args.decode) != 1:
                raise ValueError("expected one clock outcome")
            print(
                json.dumps(
                    {
                        "clock_outcome": args.decode[0],
                        "energy_Ha": decode(p, args.decode[0]),
                    }
                )
            )
        except ValueError as exc:
            parser.error(str(exc))
    else:
        step_error = (p.time * p.coefficient_bound) ** 2 / (2 * p.slices)
        print(
            json.dumps(
                dict(
                    vars(p),
                    **(
                        {
                            "format": RECIPE_FORMAT,
                            "stages": program,
                            "decoder": "signed_clock_plus_core",
                        }
                        if program is not None
                        else {}
                    ),
                    wires=p.wires,
                    bin_width_Ha=2 * pi / (p.time * 2**p.bits),
                    product_formula_energy_bound_Ha=2
                    * asin(min(1, step_error / 2))
                    / p.time,
                    total_product_sweeps=p.slices * ((1 << p.bits) - 1),
                    gates=list(islice(circuit(path, p, program), args.preview)),
                ),
                indent=2,
            )
        )
