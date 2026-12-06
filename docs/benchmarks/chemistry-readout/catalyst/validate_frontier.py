"""Validate the frontier comparison and unchanged public choices."""

from summarize_frontier import cells
from summarize_factor import cells as previous
from statistics import median

if __name__ == "__main__":
    for file in [
        "frontier_chain.csv",
        "frontier_screen.csv",
        "pack_chain.csv",
        "pack_screen.csv",
        "frontier_confirm.csv",
    ]:
        data = list(cells(file))
        for k, a, b in data:
            assert bool(a) == bool(b)
            if a:
                assert a["route"] == b["route"]
                if b["lanes"]:
                    assert b["route"] == "PartialPaths"
                    assert 1 <= int(b["lanes"]) <= 64
                    assert 0 < int(b["products"]) <= int(b["flat_products"]) // 2
                    assert 0 <= float(b["max_rel"]) < 1e-8
        print(file, len(data))
    transfer = list(previous("frontier_transfer.csv"))
    assert {k for k, *_ in transfer} == {k for k, *_ in previous("partial_confirm.csv")}
    assert all(r["old"] == r["new"] for k, r, t, m in transfer)
    print(
        len(transfer),
        "transfer cells, median ratio",
        median(t["old"] / t["new"] for k, r, t, m in transfer),
    )
