"""Price matrix shapes on saved sliced trees; no numerical tensors are contracted."""

import json
from collections import Counter
from pathlib import Path

import cotengra as ct

from amplitude_slicing import EDITOR, dimensions, network


def profile(step):
    circuit = json.loads(EDITOR.read_bytes())
    labels, _, _ = network(circuit, step)
    labels = [[ct.get_symbol(i) for i in row] for row in labels]
    plan = json.loads(
        Path(__file__).with_name(f"next_amplitude_{step}_tree.json").read_text()
    )
    tree = ct.ContractionTree.from_path(
        labels, "", dimensions(labels), ssa_path=plan["path"]
    )
    for index in plan["cuts"]:
        tree.remove_ind_(index)
    costs = Counter()
    for node, left, right in tree.traverse():
        a, b = set(tree.get_legs(left)), set(tree.get_legs(right))
        assert not a & b & set(tree.get_legs(node)), (
            "batched multiplication needs separate accounting"
        )
        m, n = sorted((2 ** len(a - b), 2 ** len(b - a)))
        k = 2 ** len(a & b)
        costs[m, k, n] += m * k * n * tree.nslices
    total = sum(costs.values())
    assert total == int(tree.contraction_cost())
    return dict(
        step=step,
        total_multiplications=total,
        square_fraction=sum(v for (m, k, n), v in costs.items() if m == k == n) / total,
        four_by_four_fraction=sum(v for (m, k, n), v in costs.items() if m == k == 4)
        / total,
        largest_shape_groups=[
            dict(m=m, k=k, n=n, fraction=v / total)
            for (m, k, n), v in costs.most_common(5)
        ],
    )


if __name__ == "__main__":
    print(json.dumps([profile(step) for step in (45, 49)], indent=2))
