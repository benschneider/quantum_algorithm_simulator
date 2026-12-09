"""Change the strip orientation at window boundaries using adjacent wire exchanges."""
from time import perf_counter

import numpy as np

from approx_sample import SWAP
from strip_mps import StripMPS
from strip_path import compress_from_right


def choose_groups(candidates, current, window):
    def crossings(groups):
        site = {q: i for i, group in enumerate(groups) for q in group}
        count = 0
        for moment in window:
            for op in moment:
                sites = [site[q] for q in op.qubits]
                if len(sites) == 2:
                    if abs(sites[0] - sites[1]) > 1:
                        return float("inf")
                    count += sites[0] != sites[1]
        return count

    return min(candidates, key=lambda groups: (crossings(groups), groups != current))


def regroup(state, target, swap_cap, *, on_loss=None):
    wires = [q for group in target for q in group]
    chain = state.to_chain(wires)
    chain.cap = swap_cap
    exchanges = 0
    for destination, wire in enumerate(range(len(wires))):
        for k in range(chain.site_of[wire] - 1, destination - 1, -1):
            chain.adjacent(k, SWAP, on_loss=on_loss)
            chain.exchange_labels(k)
            exchanges += 1
    chain.move_center(0)
    new = StripMPS(target, state.cap)
    start = 0
    for i, group in enumerate(target):
        tensor = chain.a[start]
        for b in chain.a[start + 1:start + len(group)]:
            tensor = np.tensordot(tensor, b, axes=(-1, 0)).reshape(tensor.shape[0], -1, b.shape[-1])
        new.a[i] = tensor
        start += len(group)
    # Internal bonds that did not undergo a SWAP can still exceed the output cap.
    if any(a.shape[-1] > new.cap for a in new.a):
        compress_from_right(new, 0, len(target) - 1, on_loss=on_loss)
    return new, dict(exchanges=exchanges, losses_on_exchange=chain.truncations_above_1e_14,
                     losses_on_repacking=new.truncations,
                     max_discarded_weight=max(chain.max_discarded_weight, new.max_discarded_weight))


def evolve_moving(groups, moments, cap, *, swap_cap=None, fixed_rows=False, return_to_columns=True,
                  regroup_fn=regroup):
    columns = tuple(tuple(g) for g in groups)
    rows_by_key = {}
    for column in columns:
        for wire in column:
            rows_by_key.setdefault(wire.row, []).append(wire)
    rows = tuple(tuple(group) for _, group in sorted(rows_by_key.items()))
    layouts = (columns, rows)
    current = rows if fixed_rows else columns
    state = StripMPS(current, cap)
    moments = list(moments)
    changes = []
    planned = []
    gate_losses = gates = crossing_gates = 0
    swap_cap = cap if swap_cap is None else swap_cap
    if swap_cap < 1:
        raise ValueError("exchange bond cap must be positive")

    def switch(target, start):
        nonlocal state, current
        tick = perf_counter()
        state, losses = regroup_fn(state, target, swap_cap)
        current = target
        changes.append(dict(after_moments=start, to="rows" if current == rows else "columns",
                            seconds=perf_counter() - tick, **losses))

    for start in range(0, len(moments), 8):
        window = moments[start:start + 8]
        chosen = rows if fixed_rows else choose_groups(layouts, current, window)
        if chosen != current:
            switch(chosen, start)
        before = state.truncations
        for moment in window:
            for op in moment:
                gates += 1
                crossing_gates += len({state.locations[q][0] for q in op.qubits}) > 1
        state.evolve(window, schedule="by-cut")
        gate_losses += state.truncations - before
        planned.append("columns" if current == columns else "rows")
    if return_to_columns and current != columns:
        switch(columns, len(moments))
    return state, dict(gates=gates, crossing_gates=crossing_gates, layout_by_window=planned,
                       swap_cap=swap_cap, conversions=changes, gate_truncations=gate_losses)
