"""Evaluate slices of one NumPy network, retaining one chosen subtree between slices."""

from cotengra.contract import einsum, extract_contractions, tensordot


def evaluate(tree, arrays, node, indices):
    """Return one result per requested slice and the number of cache hits.

    The tree, input values and input axis orders must remain fixed for the
    duration of this call. The cache lives only within the call. Passing None
    as the node uses the standard NumPy contractor for all slices.
    """
    if node is None:
        return [
            tree.contract_slice(
                arrays, index, implementation="cotengra", backend="numpy", autojit=False
            )
            for index in indices
        ], 0

    steps = extract_contractions(tree)
    # extract_contractions numbers its binary merges in traversal order after
    # the input tensors. It can also prepend in-place unary simplifications.
    merge_steps = [step for step in steps if step[2] is not None]
    inside = set(tree.get_subgraph(node))
    leaves = inside.copy()
    target = None
    for (parent, _, _), (out, left, right, _, _, _) in zip(
        tree.traverse(), merge_steps, strict=True
    ):
        if left in inside and right in inside:
            inside.add(out)
        if parent == node:
            target = out
    if target is None:
        raise ValueError("Choose an internal contraction-tree node")
    leaf_axes = {axis for leaf in leaves for axis in tree.inputs[leaf]}
    keys = tuple(axis for axis in tree.sliced_inds if axis in leaf_axes)
    # A hit skips each operation internal to the selected subtree, including
    # unary input simplifications. Every other operand and permutation stays
    # exactly as in the original ordered schedule.
    remainder = tuple(step for step in steps if step[0] not in inside)
    final = merge_steps[-1][0]
    previous_key = None
    cached = None
    results = []
    hits = 0
    for index in indices:
        if not 0 <= index < tree.nslices:
            raise ValueError("Slice index outside the contraction tree")
        assignments = tree.slice_key(index)
        key = tuple(assignments[axis] for axis in keys)
        temps = dict(enumerate(tree.slice_arrays(arrays, index)))
        if key == previous_key:
            hits += 1
            temps[target] = cached
            schedule = remainder
        else:
            cached = None
            previous_key = key
            schedule = steps
        for out, left, right, dot, arg, perm in schedule:
            if right is None:
                temps[out] = einsum(arg, temps.pop(out))
            elif dot:
                temps[out] = tensordot(temps.pop(left), temps.pop(right), arg)
                if perm:
                    temps[out] = temps[out].transpose(perm)
            else:
                temps[out] = einsum(arg, temps.pop(left), temps.pop(right))
            if out == target:
                cached = temps[out]
        results.append(temps.pop(final))
    return results, hits
