"""Run a sequence of public lookups in each fresh process and compare all bytes."""

import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

from block_trials import addresses
from random_block_scaling import random_gates
from run import HERE, fixture, measured

CASES = ((53, 256), (1209, 256), (1420, 256), (1400, 256), (1420, 4096))


def inputs(tmp, seed, count, support=False):
    gates = fixture(22, seed, "mixed") if seed == 53 else random_gates("shuffled", seed)
    qs = addresses(22, count, "scattered")
    # A central rotation is likely to affect both the tensors and the state.
    ix = next(
        i for i, s in enumerate(gates) if i >= len(gates) // 2 and s.startswith("Ry ")
    )

    def angle(value):
        changed = gates.copy()
        original = changed[ix].split()
        changed[ix] = " ".join(original[:2] + [str(value)])
        return changed

    arg = float(gates[ix].split()[2])
    changed = angle(arg + 0.13)
    extra = gates[:ix] + ["CX 21 0"] + gates[ix:]
    query = {
        "same": qs,
        "reversed": qs[::-1],
        "other": qs[:-1] + [next(i for i in range(count + 2) if i not in qs)],
    }
    ops = dict(base=gates, angle=changed, zero=angle(0), extra=extra)
    frames = [
        ("first", "base", "same"),
        ("repeat", "base", "same"),
        ("angle", "angle", "same"),
        ("reversed", "angle", "reversed"),
        ("changed", "angle", "other"),
        ("zero", "zero", "same"),
        ("edge", "extra", "same"),
        ("back", "base", "same"),
    ]
    if count > 256:
        frames = frames[:3]
    if support:
        ops = {"base": gates + ["Ry 18 0"], "angle": gates + ["Ry 18 0.13"]}
        frames = frames[:3] + [("back", "base", "same")]
    for key, lines in ops.items():
        (tmp / key).write_text("\n".join(lines))
    for key, values in query.items():
        (tmp / key).write_text("\n".join(map(str, values)))
    (tmp / "manifest").write_text("\n".join(g + " " + q for _, g, q in frames))
    return frames, query


def oracle(tmp, frames, queries):
    union = sorted(set(q for _, _, key in frames for q in queries[key]))
    f = tmp / "allkeys"
    f.write_text("\n".join(map(str, union)))
    results = {}
    for g in dict.fromkeys(g for _, g, _ in frames):
        subprocess.run(
            [sys.executable, HERE / "run.py", "worker", "22", tmp / g, f, tmp / "ref"],
            stdout=sys.stderr,
            check=True,
        )
        ref = np.fromfile(tmp / "ref", "<c16")
        assert len(ref) == len(union)
        results[g] = dict(zip(union, ref))
    return [np.array([results[g][q] for q in queries[key]]) for _, g, key in frames]


def bench(before, after, verify=False, support=False):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(
        "seed count trial workers build frame method ms peak_MiB batch_digest shots_digest qulacs_error".split()
    )
    with tempfile.TemporaryDirectory() as path:
        tmp = Path(path)
        for seed, count in ((1420, 256),) if support else CASES:
            frames, queries = inputs(tmp, seed, count, support)
            refs = oracle(tmp, frames, queries) if verify else None
            expected = {}
            size = count * 16
            shots = 768 * 16 if verify else 0
            for trial in [-1] if verify else range(4):
                for w in (4,) if verify else (1, 4)[:: (-1 if trial % 2 else 1)]:
                    for side, worker in [("before", before), ("after", after)][
                        :: (-1 if trial % 2 else 1)
                    ]:
                        args = [worker, tmp] + (["shots"] if verify else [])
                        fields, _, peak = measured(args, w)
                        lines = ",".join(fields).splitlines()
                        data = (tmp / "output").read_bytes()
                        assert len(data) == len(frames) * (size + shots) and len(
                            lines
                        ) == len(frames)
                        values = {}
                        for i, (line, (frame, _, _)) in enumerate(zip(lines, frames)):
                            method, ms = line.split(",")
                            a = i * (size + shots)
                            raw = data[a : a + size]
                            sampled = data[a + size : a + size + shots]
                            got = (method, raw, sampled)
                            assert expected.setdefault(i, got) == got, (seed, count, i)
                            values[frame] = np.frombuffer(raw, "<c16")
                            err = ""
                            if refs:
                                err = np.max(abs(refs[i] - values[frame]))
                                assert err < (1e-12 if method == "Blocks" else 1e-7)
                            out.writerow(
                                (
                                    seed,
                                    count,
                                    trial,
                                    w,
                                    side,
                                    frame,
                                    method,
                                    ms,
                                    peak,
                                    hashlib.sha256(raw).hexdigest(),
                                    hashlib.sha256(sampled).hexdigest()
                                    if sampled
                                    else "",
                                    err,
                                )
                            )
                        assert np.array_equal(values["repeat"], values["first"])
                        assert not np.array_equal(values["angle"], values["first"])
                        if "reversed" in values:
                            assert np.array_equal(
                                values["angle"], values["reversed"][::-1]
                            )
                            assert np.array_equal(values["first"], values["back"])


if __name__ == "__main__":
    bench(
        *map(Path, sys.argv[1:3]),
        verify="--verify" in sys.argv[3:],
        support="--support" in sys.argv[3:],
    )
