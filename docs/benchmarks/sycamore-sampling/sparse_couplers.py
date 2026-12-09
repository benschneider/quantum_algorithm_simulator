"""Compare fused and sparsity-preserving tensors on the same saved sliced tree."""
import argparse
import csv
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import time

import cotengra as ct
from cotengra.contract import tensordot
import numpy as np
from scipy.sparse import csr_matrix

from amplitude_slicing import EDITOR, dimensions, network, peak_rss_mib


def sparse_left(a, b, la, rb):
    # Keep both the dense packing buffer and each CSR product tile small.
    left = tuple(i for i in range(a.ndim) if i not in la)
    right = tuple(i for i in range(b.ndim) if i not in rb)
    k = math.prod(a.shape[i] for i in la)
    m = a.size // k
    weight = csr_matrix(a.transpose((*left, *la)).reshape(m, k))
    source = b.transpose((*rb, *right))
    left_shape = tuple(a.shape[i] for i in left)
    right_shape = tuple(b.shape[i] for i in right)
    tile = [1] * len(right)
    room = max(1, (1 << 16) // max(k, m))
    for i in reversed(range(len(right))):
        tile[i] = min(room, right_shape[i])
        room //= tile[i]
    if tuple(tile) == right_shape:
        return (weight @ source.reshape(k, -1)).reshape(left_shape + right_shape)
    out = np.empty(left_shape + right_shape, dtype=b.dtype)
    for start in product(*(range(0, n, size) for n, size in zip(right_shape, tile))):
        chunk = tuple(slice(i, min(i + size, n)) for i, size, n in zip(start, tile, right_shape))
        target = out[(Ellipsis, *chunk)]
        target[...] = (weight @ source[(Ellipsis, *chunk)].reshape(k, -1)).reshape(target.shape)
    return out


class SparseKernels:
    def __init__(self):
        self.merges = 0
        self.skipped = 0

    def contract(self, a, b, axes):
        smaller = a if a.size <= b.size else b
        if smaller.size <= 64:
            nnz = int(np.count_nonzero(smaller))
            if 2 * nnz <= smaller.size:
                la, rb = axes
                self.merges += 1
                k = math.prod(a.shape[i] for i in la)
                if smaller is a:
                    self.skipped += (a.size - nnz) * (b.size // k)
                    return sparse_left(a, b, la, rb)
                self.skipped += (b.size - nnz) * (a.size // k)
                swapped = sparse_left(b, a, rb, la)
                pivot = b.ndim - len(rb)
                return swapped.transpose((*range(pivot, swapped.ndim), *range(pivot)))
        return tensordot(a, b, axes)


def run(path, mode):
    plan = json.loads(path.read_text())
    source = EDITOR.read_bytes()
    assert hashlib.sha256(source).hexdigest() == plan["sha256"]
    seed = json.loads(source)
    start = time.perf_counter()
    inputs, arrays, scalar = network(seed, plan["depth"], preserve_couplers=mode != "fused")
    sparse_leaves = sum(1 for a in arrays if a.size == 16 and np.count_nonzero(a) == 6)
    inds = [[ct.get_symbol(i) for i in term] for term in inputs]
    tree = ct.ContractionTree.from_path(inds, "", dimensions(inds), ssa_path=plan["path"])
    for i in plan["sliced_indices"]:
        tree.remove_ind_(ct.get_symbol(i))
    kernels = SparseKernels()
    implementation = (np.einsum, kernels.contract) if mode == "sparse" else "cotengra"
    parts = [complex(tree.contract_slice(arrays, i, backend="numpy", autojit=False,
                                         implementation=implementation)) for i in range(tree.nslices)]
    amp = scalar * complex(math.fsum(x.real for x in parts), math.fsum(x.imag for x in parts))
    elapsed = time.perf_counter() - start
    refs = Path(__file__).with_name("amplitude_reference.csv")
    with refs.open() as f:
        ref = next(r for r in csv.DictReader(f) if int(r["step"]) == plan["depth"])
    expected = complex(float(ref["cirq_quimb_real"]), float(ref["cirq_quimb_imag"]))
    error = abs((amp - expected) / expected)
    assert error < 1e-11, (expected, amp)
    peak = peak_rss_mib()
    assert peak <= plan["cap_mib"], peak
    return dict(step=plan["depth"], mode=mode, seconds=elapsed, peak_rss_mib=peak,
                sparse_leaves=sparse_leaves, slices=tree.nslices, sparse_merges=kernels.merges,
                skipped_macs=kernels.skipped, total_macs=int(tree.contraction_cost()),
                real=amp.real, imag=amp.imag, relative_error=error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("mode", choices=("fused", "relocated", "sparse"))
    args = parser.parse_args()
    print(json.dumps(run(args.plan, args.mode)))
