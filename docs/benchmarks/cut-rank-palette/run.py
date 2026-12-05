"""Release comparison of value and handle storage on graph-phase frontiers."""

import csv
import random
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cut-rank"))
from probe import (  # noqa: E402
    ONE,
    ZERO,
    bipartite_reference,
    build,
    cut_width,
    exhaustive,
    graph,
    interleave,
    measured,
    numerator,
)


def rotate(x, k):
    return tuple(
        (x[(i - k) % 4] if (i - k) % 8 < 4 else -x[(i - k) % 4]) for i in range(4)
    )


def independently_count(rows, phases, address, writer, case, query):
    values = {0: ONE}
    for i, row in enumerate(rows):
        out = {}
        for key, value in values.items():
            rest = key & ~(1 << i)
            k = phases[i] ^ ((((key ^ address) >> i) & 1) << 2)
            for dest, term in ((rest, value), (rest ^ row, rotate(value, k))):
                out[dest] = tuple(a + b for a, b in zip(out.get(dest, ZERO), term))
        values = out
        palette = set(values.values()) - {ZERO}
        orbits = {max(rotate(v, k) for k in range(8)) for v in palette}
        writer.writerow(
            [
                *case,
                query,
                i + 1,
                len(values),
                sum(v != ZERO for v in values.values()),
                len(palette),
                len(orbits),
            ]
        )
    return values[0]


def enumerate_random(rows, phases, queries):
    # A phase byte for every full computational path. Independent of the cut DP.
    angles = bytearray([0])
    for q, phase in enumerate(phases):
        incident = sum(1 << i for i in range(q) if rows[i] >> q & 1)
        angles.extend(
            bytes(
                (v + phase + 4 * ((x & incident).bit_count() & 1)) % 8
                for x, v in enumerate(angles)
            )
        )
    results = []
    for y in queries:
        counts = [0] * 8
        for x, v in enumerate(angles):
            counts[v ^ (4 * ((x & y).bit_count() & 1))] += 1
        results.append(tuple(counts[i] - counts[i + 4] for i in range(4)))
    return results


def main(out):
    cases = [
        ("rank4", n, order)
        for n in [16, 64, 96, 128]
        for order in ["wire", "interleaved"]
    ]
    cases += [("random", n, "wire") for n in [8, 20]]
    cases += [
        ("matching", 20, "wire"),
        ("matching", 20, "interleaved"),
        ("equal", 20, "wire"),
    ]
    out.mkdir(exist_ok=True, parents=True)
    with (
        tempfile.TemporaryDirectory() as folder,
        (out / "trials.csv").open("w") as tf,
        (out / "layers.csv").open("w") as lf,
    ):
        temp = Path(folder)
        small = build(temp, HERE / "lookup.rs", ["libc"]).rename(temp / "i128-worker")
        large = build(
            temp,
            HERE / "lookup.rs",
            ["libc", "num_bigint"],
            rustc_args=["--cfg", "arbitrary"],
        )
        for binary in (small, large):
            subprocess.run([binary, "--check-units"], check=True)
        trials, layers = (csv.writer(f, lineterminator="\n") for f in (tf, lf))
        prefix = ["family", "wires", "order", "seed"]
        trials.writerow(
            [
                *prefix,
                "width",
                "trial",
                "storage",
                "batch_ms",
                "incremental_heap_bytes",
                "peak_rss_MiB",
            ]
        )
        layers.writerow(
            [
                *prefix,
                "query",
                "layer",
                "keys",
                "nonzero",
                "distinct_nonzero",
                "unit_orbits_nonzero",
            ]
        )
        for family, n, order in cases:
            worker = large if n >= 127 else small
            for seed in (42, 159):
                rows = graph(n, "matching" if family == "equal" else family, seed)
                rng = random.Random(n + seed)
                phases = [int(rng.random() < 0.75) for _ in rows]
                if family == "equal":
                    phases = [0] * n
                queries = [0, (1 << n) - 1, rng.getrandbits(n), rng.getrandbits(n)]
                expected = [numerator(rows, phases, y)[0] for y in queries]
                if family == "rank4":
                    lrng = random.Random(seed)
                    labels = [lrng.randrange(1, 16) for _ in rows]
                    assert expected == [
                        tuple(bipartite_reference(labels, phases, y)) for y in queries
                    ]
                if family == "random":
                    assert expected == enumerate_random(rows, phases, queries)
                if n <= 8:
                    assert expected == [exhaustive(rows, phases, y) for y in queries]
                if family in ("equal", "matching"):
                    # Tensor product of independent two-wire mixed-phase blocks.
                    from probe import multiply

                    for y, want in zip(queries, expected):
                        val = ONE
                        for i in range(n // 2):
                            j = i + n // 2
                            pair_address = (y >> i & 1) | ((y >> j & 1) << 1)
                            val = multiply(
                                val,
                                exhaustive(
                                    [2, 0], [phases[i], phases[j]], pair_address
                                ),
                            )
                        assert val == want
                if order == "interleaved":
                    rows, perm = interleave(rows)
                    phases = [phases[i] for i in perm]
                    queries = [
                        sum((y >> q & 1) << i for i, q in enumerate(perm))
                        for y in queries
                    ]
                case = [family, n, order, seed]
                width = cut_width(rows)
                assert width <= 10
                for j, (y, want) in enumerate(zip(queries, expected)):
                    assert independently_count(rows, phases, y, layers, case, j) == want
                fixture = temp / "fixture"
                fixture.write_text(
                    "\n".join(
                        " ".join(map(str, group)) for group in (rows, phases, queries)
                    )
                )
                methods = ["inline", "intern", "units"]
                for trial in range(3):
                    for m in methods[trial:] + methods[:trial]:
                        fields, _, rss = measured([worker, m, fixture], 1)
                        assert list(map(int, fields[2:])) == [
                            x for value in expected for x in value
                        ]
                        trials.writerow(
                            [
                                *case,
                                width,
                                trial + 1,
                                m,
                                fields[0],
                                fields[1],
                                round(rss, 4),
                            ]
                        )
                tf.flush()
                lf.flush()


if __name__ == "__main__":
    main(Path(sys.argv[1]))
