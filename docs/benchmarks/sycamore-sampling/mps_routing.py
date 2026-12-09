"""Choose MPS site permutations using the pending two-wire gate sequence."""


def routing_moves(initial_order, pairs, beam_width=8, horizon=8):
    # Each candidate stores (cost so far, linked history). Tensor values and
    # measurement outcomes are never consulted.
    beam = {tuple(initial_order): (0, None)}
    for t, (a, b) in enumerate(pairs):
        candidates = {}
        for order, (cost, history) in beam.items():
            i, j = sorted((order.index(a), order.index(b)))
            cost += j - i - 1
            outside_left, middle, outside_right = order[:i], order[i + 1:j], order[j + 1:]
            # Bring both operands to k and k+1. Exchanging the two output
            # legs costs no additional split if the labels follow the legs.
            for k in range(i, j):
                head = outside_left + middle[:k - i]
                tail = middle[k - i:] + outside_right
                for flip in (False, True):
                    pair = (order[j], order[i]) if flip else (order[i], order[j])
                    new = head + pair + tail
                    if new not in candidates or cost < candidates[new][0]:
                        candidates[new] = (cost, (history, (k, flip)))

        upcoming = pairs[t + 1:t + 1 + horizon]

        def score(item):
            order, (cost, _) = item
            distance = sum((abs(order.index(u) - order.index(v)) - 1) / rank
                           for rank, (u, v) in enumerate(upcoming, 1))
            return cost + distance, cost, order

        beam = dict(sorted(candidates.items(), key=score)[:beam_width])
    cost, history = min(beam.values(), key=lambda item: item[0])
    moves = []
    while history is not None:
        history, move = history
        moves.append(move)
    moves.reverse()
    return moves, cost
