import ast
import csv


def eager(masks, limit):
    all_ = 0
    for m in masks:
        all_ |= m
    bits = [1 << i for i in range(64) if all_ >> i & 1]
    best = {0: 0}
    for j in range(1, 1 << len(bits)):
        end = sum(b for i, b in enumerate(bits) if j >> i & 1)
        best[end] = 10000
        for b in bits:
            if not end & b:
                continue
            start = end ^ b
            before = 0
            after = 0
            batch = []
            for m in masks:
                if not m & ~start:
                    before |= m
                elif m & ~end:
                    after |= m
                else:
                    batch.append(m)
            work = best[start]
            for i, m in enumerate(batch):
                before |= m
                future = after
                for x in batch[i:]:
                    future |= x
                cost = 1 << (before & future).bit_count()
                if cost > limit:
                    work = 10000
                    break
                work += cost
            best[end] = min(work, best[end])
    return best[all_]


for f in ["order_oracle", "order_pack"]:
    rows = []
    for r in csv.DictReader(open(f + ".csv")):
        if not r["capped_optimal"]:
            continue
        masks = ast.literal_eval(r["scopes"])
        optimal = int(r["capped_optimal"])
        costs = [
            eager(ms, 16)
            for ms in [
                masks,
                masks[::-1],
                sorted(masks, key=int.bit_count),
                sorted(masks, key=int.bit_count, reverse=True),
            ]
        ]
        rows.append([c / optimal for c in costs])
        if (r["width"], r["shape"]) == ("48", "ladder"):
            print(r["seed"], optimal, costs)
    print(f, len(rows), [sum(r[i] for r in rows) / len(rows) for i in range(4)])
