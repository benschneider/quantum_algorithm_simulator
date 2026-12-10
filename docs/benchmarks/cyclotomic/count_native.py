"""Compare two native public amplitude binaries on identical inputs in fresh processes.

Build the phase_count_lookup release example before and after the change; save
the first binary. Times measured inside the binary include planning and readout.
"""

import argparse
import cmath
import hashlib
import json
import math
from pathlib import Path
import statistics
import struct
import tempfile

from count_sweep import HERE, ROOT, fixture, timed_worker


def cases():
    hybrid = json.loads((HERE / "count-hybrid.json").read_text())
    for saved in hybrid["cases"]:
        n, layout, batch = saved["width"], saved["layout"], saved["batch"]
        circuit = fixture(n, layout, 311)
        words = saved["words"]
        zeros = [i for i, word in enumerate(words) if word.bit_count() % 2]
        yield (
            f"{n} {layout} {batch}",
            circuit,
            words,
            saved["reference"],
            saved["source"],
            zeros,
        )
        if n == 128 and layout == "shuffled" and batch == "allowed":
            # The connected graph is invariant under complementing every input bit.
            odd = [w ^ 1 for w in words]
            assert all(w.bit_count() % 2 for w in odd)
            yield (
                "128 shuffled forbidden",
                circuit,
                odd,
                [[0.0, 0.0]] * len(odd),
                "analytic odd-parity cancellation",
                list(range(len(odd))),
            )

    sycamore = json.loads(
        (ROOT / "crates/quantsim_core/circuits/sycamore_sampling_53.json").read_text()
    )
    refs = json.loads(
        (
            HERE.parent / "sycamore-sampling/sparse-query-reference-results.json"
        ).read_text()
    )
    entry = next(s for s in refs if s["step"] == 33 and s["pattern"] == "clusters")
    words = [x["address"] for x in entry["words"]]
    # In the first moment each wire has its own half-power of a Pauli axis.
    # Acting on |0> gives (1+i)/2 at 0 and exp(i*pi*phase)*(1-i)/2 at 1.
    amplitudes = []
    first = sycamore["steps"][0]
    assert sorted(g["qubits"][0] for g in first) == list(range(53))
    for word in words:
        z = 1.0 + 0j
        for g in first:
            if g["id"] == "PhasedXPow":
                phase, power = g["params"]
            else:
                phase = {"XPow": 0.0, "YPow": 0.5}[g["id"]]
                (power,) = g["params"]
            assert power == 0.5
            z *= (
                (1 - 1j) * cmath.exp(1j * math.pi * phase) / 2
                if word >> g["qubits"][0] & 1
                else (1 + 1j) / 2
            )
        amplitudes.append([z.real, z.imag])
    for depth, reference, label in [
        (1, amplitudes, "analytic product state"),
        (33, [x["cirq"] for x in entry["words"]], "stored Cirq+quimb complex128"),
    ]:
        yield (
            f"53 Sycamore step {depth}",
            {"num_qubits": 53, "steps": sycamore["steps"][:depth]},
            words,
            reference,
            label,
            [],
        )


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def record(case, values):
    expected = [complex(*v) for v in case["reference"]]
    if len(values) != len(expected):
        raise ValueError("query count changed")
    actual = [complex(*v) for v in values]
    if any(not math.isfinite(z.real) or not math.isfinite(z.imag) for z in actual):
        raise ValueError("nonfinite amplitude")
    errors = [abs(a - b) for a, b in zip(actual, expected)]
    forbidden = set(case["certified_zero_indices"])
    rel = max(
        (
            e / abs(v)
            for i, (e, v) in enumerate(zip(errors, expected))
            if i not in forbidden and abs(v) > 1e-56
        ),
        default=0,
    )
    abs_err = max(errors, default=0)
    if abs_err > 2e-12 or rel > 2e-6:
        raise ValueError((case["case"], abs_err, rel))
    return {
        "max_absolute_error": abs_err,
        "max_relative_nonzero": rel,
        "exact_zeros": sum(actual[i] == 0 for i in forbidden),
        "max_forbidden_residual": max((abs(actual[i]) for i in forbidden), default=0),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", required=True, type=Path)
    p.add_argument(
        "--after",
        type=Path,
        default=ROOT / "target/release/examples/phase_count_lookup",
    )
    p.add_argument("--trials", default=5, type=int)
    p.add_argument("--output", required=True, type=Path)
    opts = p.parse_args()
    binaries = {"before": opts.before.resolve(), "after": opts.after.resolve()}
    hashes = {route: digest(file) for route, file in binaries.items()}
    if len(set(hashes.values())) < 2 or opts.trials < 1:
        p.error("provide distinct release binaries and at least one trial")
    report = {
        "trials": opts.trials,
        "binary_sha256": hashes,
        "time": "native planning + batch lookup after decode; separate wall includes launch and JSON",
        "threads": 1,
        "peak": "per-process OS peak RSS in MiB",
        "worker_limits": {"seconds": 15, "rss_mib": 1024},
        "cases": [],
    }
    with tempfile.TemporaryDirectory() as tmp:
        cp, wp = Path(tmp) / "circuit.json", Path(tmp) / "words.json"
        for name, circuit, words, reference, source, zero_indices in cases():
            cp.write_text(json.dumps(circuit))
            wp.write_text(json.dumps(words))
            case = {
                "case": name,
                "wires": circuit["num_qubits"],
                "gates": sum(map(len, circuit["steps"])),
                "circuit_sha256": digest(cp),
                "words": words,
                "source": source,
                "reference": reference,
                "certified_zero_indices": zero_indices,
                "runs": [],
            }
            pairs = []
            same = True
            for trial in range(opts.trials):
                times = {}
                values_digest = {}
                order = ("before", "after") if trial % 2 == 0 else ("after", "before")
                for route in order:
                    result = timed_worker(
                        [binaries[route], cp, wp], limit_mib=1024, timeout=15
                    )
                    if "amplitudes" not in result:
                        raise RuntimeError((name, route, result))
                    values = result.pop("amplitudes")
                    check = record(case, values)
                    if route == "after" and check["exact_zeros"] != len(zero_indices):
                        raise ValueError(
                            (name, "certified zero returned a residue", check)
                        )
                    payload = b"".join(struct.pack("<dd", *v) for v in values)
                    values_digest[route] = hashlib.sha256(payload).hexdigest()
                    case["runs"].append(
                        dict(
                            trial=trial,
                            route=route,
                            amplitudes_sha256=values_digest[route],
                            **result,
                            **check,
                        )
                    )
                    times[route] = result["seconds"]
                same &= values_digest["before"] == values_digest["after"]
                pairs.append(times["after"] / times["before"])
            case["paired_median_after_over_before"] = statistics.median(pairs)
            case["bitwise_identical_across_routes"] = same
            report["cases"].append(case)
            opts.output.write_text(json.dumps(report, indent=2) + "\n")
            ms = [
                round(
                    1000
                    * statistics.median(
                        r["seconds"] for r in case["runs"] if r["route"] == route
                    ),
                    3,
                )
                for route in binaries
            ]
            print(
                name,
                ms,
                "ms; paired ratio",
                round(statistics.median(pairs), 3),
                flush=True,
            )


if __name__ == "__main__":
    main()
