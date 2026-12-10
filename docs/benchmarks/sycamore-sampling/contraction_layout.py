"""Price operand reshapes for the NumPy/cotengra GEMM path on a fixed tree.

Pass the selected tree itself to contract_slice with implementation="cotengra".
An SSA path alone omits explicit intermediate axis orders. Costs count bytes
copied into reshape buffers once per slice, excluding traffic inside BLAS.
"""


def _flattenable(indices, strides, sizes):
    """Whether a C-order reshape can flatten this group without repacking."""
    axes = [i for i in indices if sizes[i] > 1]
    return all(strides[a] == strides[b] * sizes[b] for a, b in zip(axes, axes[1:]))


def packed_bytes(tree, arrays):
    """Estimate NumPy operand reshape copies per slice. Excludes BLAS-internal packing."""
    sizes = tree.size_dict
    leaves = tree.slice_arrays(arrays, 0)
    strides = {}
    for n in tree.gen_leaves():
        a = leaves[tree.node_to_input(n)]
        labels = tree.get_inds(n)
        if tuple(sizes[ix] for ix in labels) != a.shape or len(set(labels)) != len(labels):
            raise ValueError("Layout model requires distinct uncompressed input axes")
        strides[n] = dict(zip(labels, a.strides))
    itemsize = leaves[0].dtype.itemsize
    if any(a.dtype != leaves[0].dtype for a in leaves):
        raise ValueError("Layout model requires one element type")
    total = 0
    for n, left, right in tree.traverse():
        a, b = tree.get_inds(left), tree.get_inds(right)
        k = [i for i in a if i in b]
        m = [i for i in a if i not in b]
        free = [i for i in b if i not in a]
        if not tree.get_can_dot(n) or not any(sizes[i] > 1 for i in k):
            raise ValueError("Layout model requires unbatched matrix products")
        for side, groups in ((left, (m, k)), (right, (k, free))):
            stride = strides.pop(side)
            if any(not _flattenable(group, stride, sizes) for group in groups):
                total += itemsize * tree.get_size(side)
        # NumPy's matrix product returns a C-order matrix; unfolding and
        # permuting the returned tensor preserves its physical axis strides.
        stride = itemsize
        out = {}
        for i in reversed(m + free):
            out[i] = stride
            stride *= sizes[i]
        strides[n] = out
    return total


def _stride_candidate(tree, arrays, lookahead, flip):
    """Plan each GEMM's output axis order using how its consumer splits the axes."""
    tree = tree.copy()
    tree.reset_contraction_indices()
    nodes = list(tree.traverse())
    parents = {side: parent for parent, a, b in nodes for side in (a, b)}
    leaves = tree.slice_arrays(arrays, 0)
    physical = {}
    for n in tree.gen_leaves():
        labels = tree.get_inds(n)
        strides = dict(zip(labels, leaves[tree.node_to_input(n)].strides))
        physical[n] = sorted(labels, key=strides.__getitem__, reverse=True)
    for n, left, right in nodes:
        if flip and tree.get_size(left) < tree.get_size(right):
            left, right = right, left
            tree.children[n] = left, right
        a, b = physical.pop(left), physical.pop(right)
        common = set(a) & set(b)
        if tree.is_leaf(left):
            k = [i for i in tree.get_inds(left) if i in common]
        else:
            dominant = a if tree.get_size(left) >= tree.get_size(right) else b
            k = [i for i in dominant if i in common]
        ma = [i for i in a if i not in common]
        nb = [i for i in b if i not in common]
        if lookahead and n in parents:
            kept = tree.get_legs(parents[n])
            ma.sort(key=lambda i: i in kept)
            nb.sort(key=lambda i: i in kept)
        if tree.is_leaf(left):
            ma = [i for i in tree.get_inds(left) if i not in common]
        else:
            tree.info[left]["inds"] = "".join(ma + k)
        if tree.is_leaf(right):
            nb = [i for i in tree.get_inds(right) if i not in common]
        else:
            tree.info[right]["inds"] = "".join(k + nb)
        physical[n] = ma + nb
    return tree


def _target_operand(tree, parent, operand, contracted_first):
    """Attempt a physically contiguous matrix on one expensive consumer input."""
    left, right = tree.children[parent]
    sibling = right if operand == left else left
    k = set(tree.get_inds(operand)) & set(tree.get_inds(sibling))
    if not k:
        return None
    # Only the producer's children control its actual C-order GEMM output.
    # Reorder each child's surviving axes, preserving its contracted-axis order.
    desired = []
    changes = {}
    for child in tree.children[operand]:
        axes = tree.get_inds(child)
        kept = tree.get_legs(operand)
        live = [i for i in axes if i in kept]
        if not tree.is_leaf(child):
            live.sort(key=lambda i: (i in k) != contracted_first)
            changes[child] = "".join(live) + "".join(i for i in axes if i not in kept)
        desired.extend(live)
    classes = [i in k for i in desired]
    if sum(a != b for a, b in zip(classes, classes[1:])) > 1:
        return None
    # Cotengra contracts common axes in their order on the left operand.
    # Align both operands on this order when the left operand is editable.
    shared = "".join(i for i in desired if i in k)
    changes[operand] = "".join(desired)
    if operand == right:
        if tree.is_leaf(left):
            if shared != "".join(i for i in tree.get_inds(left) if i in k):
                return None
        else:
            changes[left] = shared + "".join(i for i in tree.get_inds(left) if i not in k)
    candidate = tree.copy()
    orders = {n: tree.get_inds(n) for n in tree.children}
    candidate.reset_contraction_indices()
    orders.update(changes)
    for n, order in orders.items():
        candidate.info[n]["inds"] = order
    return candidate


def _reduce_large_repacks(tree, arrays):
    nodes = [
        (side, n)
        for n, left, right in tree.traverse()
        for side in (left, right)
        if not tree.is_leaf(side)
    ]
    # Work on the expensive matrices first and keep every change profitable
    # across the whole tree, including both children of the producer.
    nodes.sort(key=lambda item: tree.get_size(item[0]), reverse=True)
    best, price = tree, packed_bytes(tree, arrays)
    for operand, parent in nodes[:48]:
        for kfirst in (True, False):
            candidate = _target_operand(best, parent, operand, kfirst)
            if candidate is not None:
                cost = packed_bytes(candidate, arrays)
                if cost < price:
                    best, price = candidate, cost
    return best, price


def select_layout(tree, arrays):
    """Choose an axis layout for this tree without mutating its contractions or cuts."""
    original = packed_bytes(tree, arrays)
    costs = {"original": original}
    best, name = tree, "original"
    for priority in ("flops", "size", "root", "leaves"):
        candidate = tree.copy()
        candidate.sort_contraction_indices(priority=priority)
        cost = packed_bytes(candidate, arrays)
        costs[priority] = cost
        if cost < costs[name]:
            best, name = candidate, priority
    for lookahead in (False, True):
        for flip in (False, True):
            candidate = _stride_candidate(tree, arrays, lookahead, flip)
            key = f"stride-lookahead{int(lookahead)}-swaps{int(flip)}"
            costs[key] = packed_bytes(candidate, arrays)
            if costs[key] < costs[name] and candidate.peak_size() <= tree.peak_size():
                best, name = candidate, key
    candidate, cost = _reduce_large_repacks(best, arrays)
    costs["targeted"] = cost
    if cost < costs[name]:
        best, name = candidate, "targeted"
    return best, name, costs
