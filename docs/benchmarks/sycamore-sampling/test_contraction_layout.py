import importlib
import unittest
from unittest.mock import patch

import cotengra as ct
import numpy as np

from contraction_layout import packed_bytes, select_layout


class ContractionLayoutTest(unittest.TestCase):
    def test_original_retained_for_matrix_product_with_no_copies(self):
        tree = ct.ContractionTree.from_path(
            ["ab", "bc"], "ca", dict(a=2, b=3, c=4), path=[(0, 1)]
        )
        arrays = [np.arange(6.0).reshape(2, 3), np.arange(12.0).reshape(3, 4)]
        chosen, name, costs = select_layout(tree, arrays)
        self.assertIs(tree, chosen)
        self.assertEqual((name, costs[name]), ("original", 0))
        result = chosen.contract_slice(
            arrays, 0, implementation="cotengra", backend="numpy", autojit=False
        )
        np.testing.assert_array_equal(result, (arrays[0] @ arrays[1]).T)

    def test_numpy_copy_traffic_and_values_of_every_slice(self):
        terms = ["abc", "cdef", "bfg", "aegh", "dh"]
        sizes = {i: 3 if i in "adg" else 2 for i in "abcdefgh"}
        tree = ct.ContractionTree.from_path(
            terms, "", sizes, ssa_path=[(0, 1), (2, 5), (3, 6), (4, 7)]
        )
        tree.remove_ind_("f")
        rng = np.random.default_rng(23)
        arrays = []
        for term in terms:
            shape = tuple(sizes[i] for i in term)
            arrays.append(rng.normal(size=shape) + 1j * rng.normal(size=shape))
        arrays[1] = np.asfortranarray(arrays[1])

        kwargs = dict(implementation="cotengra", backend="numpy", autojit=False)
        tree.contract_slice(arrays, 0, **kwargs)  # prime the baseline contractor
        operations = importlib.import_module("cotengra.contract")
        do = operations.do
        original_orders = {node: tree.get_inds(node) for node in tree.children}
        chosen, name, costs = select_layout(tree, arrays)
        self.assertLess(costs[name], costs["original"])
        self.assertEqual(original_orders, {n: tree.get_inds(n) for n in tree.children})
        self.assertEqual(chosen.sliced_inds, tree.sliced_inds)
        self.assertEqual(chosen.total_flops(), tree.total_flops())
        self.assertLessEqual(chosen.peak_size(), tree.peak_size())

        for layout in (tree, chosen):
            for i in range(tree.nslices):
                with self.subTest(layout=layout is chosen, slice=i):
                    copies = []

                    def observed(op, *args, **kw):
                        result = do(op, *args, **kw)
                        if op == "reshape" and not np.shares_memory(result, args[0]):
                            copies.append(result.nbytes)
                        return result

                    with patch.object(operations, "do", observed):
                        amplitude = layout.contract_slice(arrays, i, **kwargs)
                    self.assertEqual(sum(copies), packed_bytes(layout, arrays))
                    fixed = [
                        np.take(a, i, axis=term.index("f")) if "f" in term else a
                        for term, a in zip(terms, arrays)
                    ]
                    eq = ",".join(term.replace("f", "") for term in terms) + "->"
                    np.testing.assert_allclose(amplitude, np.einsum(eq, *fixed), rtol=2e-13)


if __name__ == "__main__":
    unittest.main()
