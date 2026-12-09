"""Compare normalized projection losses for two routes from the same incoming state."""
import math
from time import perf_counter

from strip_moving import choose_groups, regroup
from strip_mps import StripMPS
from strip_window import with_cap


class Dominated(Exception):
    """The alternative's accumulated score already exceeds the incumbent's."""


class Loss:
    def __init__(self, limit=math.inf):
        self.angle = 0.
        self.count = 0
        self.limit = limit

    def add(self, discarded):
        if not math.isfinite(discarded) or not 0 <= discarded <= 1 + 1e-12:
            raise ArithmeticError("invalid squared Schmidt weight")
        self.angle += math.asin(math.sqrt(min(1., discarded)))
        self.count += 1
        if self.angle >= self.limit:
            raise Dominated


def evolve_branch(state, window, loss):
    def observe(cut, values):
        tail = values[state.bond_caps[cut]:]
        loss.add(float(tail @ tail) / float(values @ values))

    state.observe_spectrum = observe
    try:
        state.evolve(window, schedule="by-cut")
    finally:
        state.observe_spectrum = None


def evolve_select(groups, moments, cap, *, lookahead=False, factor_prune=False):
    cols = tuple(tuple(g) for g in groups)
    rows = {}
    for col in cols:
        for q in col:
            rows.setdefault(q.row, []).append(q)
    layouts = (cols, tuple(tuple(rows[k]) for k in sorted(rows)))
    current = cols
    state = StripMPS(current, cap)
    windows = []
    moments = list(moments)
    start = 0
    while start < len(moments):
        end = min(start + 8, len(moments))
        chosen = choose_groups(layouts, current, moments[start:end])
        if lookahead:
            # Amortize a conversion across consecutive windows preferring the
            # same orientation, including a final window of single-wire gates.
            while end < len(moments):
                next_end = min(end + 8, len(moments))
                if choose_groups(layouts, chosen, moments[end:next_end]) != chosen:
                    break
                end = next_end
        window = moments[start:end]
        incumbent = state if chosen == current else with_cap(state, cap)
        stay = Loss()
        evolve_branch(incumbent, window, stay)
        trial = None
        certified_angle = None
        tick = perf_counter()
        if factor_prune and chosen != current and stay.angle > 1e-12:
            from layout_schmidt import factor_layout_certificate

            cert = factor_layout_certificate(state, chosen, cap)
            if cert is not None:
                mass = min(cert["weakest_destination_mass"], cert["weakest_exchange_mass"])
                certified_angle = math.acos(math.sqrt(mass))
        if chosen == current:
            reason = "current has fewest crossings"
        elif stay.angle <= 1e-12:
            reason = "current is lossless to tolerance"
        elif certified_angle is not None and certified_angle > stay.angle + 1e-7:
            reason = "factor spectrum rules out cheaper conversion"
        else:
            # Both branches start from the same incoming state. regroup's
            # canonicalization replaces tensors, so give it a private tensor list.
            trial = Loss(stay.angle)
            try:
                alternative, _ = regroup(with_cap(state, cap), chosen, cap, on_loss=trial.add)
                evolve_branch(alternative, window, trial)
            except Dominated:
                reason = "alternative reached current loss score"
            else:
                current = chosen
                incumbent = alternative
                reason = "switched"
        state = incumbent
        windows.append(dict(first_moment=start+1, last_moment=start+len(window),
                            layout="columns" if current == cols else "rows", reason=reason,
                            gates=sum(len(moment) for moment in window),
                            certified_angle=certified_angle, stay_angle=stay.angle, stay_projections=stay.count,
                            trial_angle=None if trial is None else trial.angle,
                            trial_projections=None if trial is None else trial.count,
                            trial_seconds=perf_counter()-tick))
        start = end
    return state, dict(windows=windows, gates=sum(w["gates"] for w in windows),
                       switches=sum(w["reason"] == "switched" for w in windows))
