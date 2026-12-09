"""Price dense one- and two-column sites on the pinned circuit without building a state.

Run: python moving_cut_cost.py SOURCE.py
"""
import argparse
from collections import Counter
from itertools import accumulate
import json
from pathlib import Path

from depth_reference import DIGEST, load_circuit


def candidate_matchings(n, start=0):
    """Enumerate the nonoverlapping column pairs on this ten-column chip."""
    if start >= n - 1:
        yield ()
    else:
        yield from candidate_matchings(n, start + 1)
        for rest in candidate_matchings(n, start + 2):
            yield (start, *rest)


def layout_cost(widths, pairs, cap):
    """Compute array sizes at saturated bond ranks, including edge constraints."""
    prefix = [0, *accumulate(widths)]
    ranks = [min(cap, 1 << min(w, prefix[-1] - w)) for w in prefix]
    items = []
    i = 0
    while i < len(widths):
        end = i + (2 if i in pairs else 1)
        physical_bits = prefix[end] - prefix[i]
        size = 16 * ranks[i] * ranks[end] * (1 << physical_bits)
        items.append((i, end, size))
        i = end
    payload = sum(size for _, _, size in items)
    largest = max(size for _, _, size in items)
    return dict(first_columns_of_pairs=list(pairs), largest_site_bytes=largest,
                largest_site_columns=[[i, end - 1] for i, end, size in items if size == largest],
                site_payload_bytes=payload, site_payload_plus_one_output_bytes=payload + largest)


def analyze(wires, moments, budget):
    sizes = Counter(q.col for q in wires)
    cols = sorted(sizes)
    if cols != list(range(len(cols))):
        raise ValueError("expected source column labels contiguous from zero")
    widths = [sizes[c] for c in cols]
    matchings = list(candidate_matchings(len(cols)))
    layout = {cap: [(pairs, layout_cost(widths, pairs, cap)) for pairs in matchings]
              for cap in (32, 128)}
    parity = {name: tuple(range(start, len(cols) - 1, 2))
              for name, start in (("even", 0), ("odd", 1))}
    windows = []
    for start in range(0, len(moments), 8):
        counts = [0] * (len(cols) - 1)
        within = 0
        for moment in moments[start:start + 8]:
            for op in moment:
                if len(op.qubits) == 1:
                    continue
                a, b = sorted(q.col for q in op.qubits)
                if a == b:
                    within += 1
                elif b == a + 1:
                    counts[a] += 1
                else:
                    raise ValueError("non-neighboring source columns")
        def coverage(pairs):
            hidden = sum(counts[i] for i in pairs)
            return dict(internalized_crossings=hidden, remaining_crossings=sum(counts) - hidden)

        best = {}
        for cap, candidates in layout.items():
            eligible = [(pairs, cost) for pairs, cost in candidates
                        if cost["site_payload_plus_one_output_bytes"] <= budget]
            if eligible:
                pairs, cost = min(eligible, key=lambda item: (
                    -sum(counts[i] for i in item[0]), item[1]["site_payload_plus_one_output_bytes"], item[0]))
                best[cap] = dict(**coverage(pairs), **cost)
            else:
                best[cap] = None
        windows.append(dict(first_moment=start + 1, last_moment=min(len(moments), start + 8),
                            within_column_two_wire_gates=within, crossings_by_cut=counts,
                            parity={k: coverage(v) for k, v in parity.items()},
                            best_by_array_budget=best))
    return dict(source_sha256=DIGEST, wire_count=len(wires), column_widths=widths,
                memory_limit_bytes=budget, number_of_candidate_layouts=len(matchings),
                bytes_model="complex128 site arrays at spatially bounded cap plus one largest-site output; "
                            "excludes array copies, SVD, BLAS workspace, and resident process overhead. "
                            "These are estimated saturated shapes, not measured RSS.",
                column_pair_bytes_rule="16 * left_rank * 2**pair_width * right_rank; "
                                       "each exterior rank <= min(cap, 2**wires_before_cut, "
                                       "2**wires_after_cut).",
                parity_layouts={cap: {k: layout_cost(widths, v, cap) for k, v in parity.items()}
                                for cap in layout},
                windows=windows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--array-budget-mib", type=int, default=4096)
    args = p.parse_args()
    q, m = load_circuit(args.source)
    print(json.dumps(analyze(q, m, args.array_budget_mib << 20), indent=2, allow_nan=False))
