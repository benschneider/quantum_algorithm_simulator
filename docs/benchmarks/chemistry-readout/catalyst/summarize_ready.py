"""Summarize measured orders with separate results for the large-batch policy."""

from summarize_admission import read, med, median


def describe(r):
    return (len(r), sum(x > 1 for x in r), min(r), median(r), max(r)) if r else ()


def summarize(panel):
    d = read("ready_" + panel + ".csv", "version")
    assert len(d) == 48
    old, new = 0, 0
    active, control, changed = [], [], []
    errors = []
    for k, v in sorted(d.items()):
        a, b = v["old"], v["new"]
        for rows in [a, b]:
            assert len(rows) == (5 if rows[0]["ms"] else 1)
        old += bool(a[0]["ms"])
        new += bool(b[0]["ms"])
        if not b[0]["ms"]:
            assert not a[0]["ms"]
            print(k, "still declined")
            continue
        limit = int(k[-1]) * (1 << int(b[0]["residual"] or 0)) > 2**20
        if limit:
            errors += b
            print(
                k,
                "products",
                a[0]["products"],
                b[0]["products"],
                "ms",
                round(med(a, "ms"), 2) if a[0]["ms"] else "-",
                round(med(b, "ms"), 2),
                "MiB",
                round(med(b, "peak_MiB"), 2),
            )
        if a[0]["ms"]:
            assert a[0]["route"] == b[0]["route"]
            if not limit:
                assert all(
                    a[0][f] == b[0][f] for f in ["products", "lanes", "flat_products"]
                )
            if any(a[0][f] != b[0][f] for f in ("products", "lanes", "flat_products")):
                changed.append(med(a, "ms") / med(b, "ms"))
            (active if limit else control).append(med(a, "ms") / med(b, "ms"))
    print("changed metrics", describe(changed))
    print(
        panel,
        "coverage",
        old,
        new,
        "over flat",
        describe(active),
        "control",
        describe(control),
    )
    print(
        "errors/RSS",
        *[
            max(float(r[f]) for r in errors)
            for f in ("max_abs", "rel_l2", "max_rel", "peak_MiB")
        ],
    )


def chunks():
    d = read("ready_chunks.csv", "mode")
    ratios = []
    for k, v in sorted(d.items()):
        assert len(v["chunked"]) == len(v["auto"]) == 7
        a, b = med(v["chunked"], "ms"), med(v["auto"], "ms")
        ratios.append(a / b)
        print(k, round(a, 2), round(b, 2))
    print("chunks", describe(ratios))


if __name__ == "__main__":
    for panel in ("retry", "introduce", "same_retry", "same_introduce"):
        summarize(panel)
    chunks()
