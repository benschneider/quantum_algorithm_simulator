import json
from pathlib import Path
import tempfile
import unittest

import cotengra as ct
import numpy as np

from restore_cuts import restore_plans, slice_ids
from reselected_amplitude import load_plan, read_prefix


class TestRestoration(unittest.TestCase):
    def test_partial_sums_keep_annotations_on_the_right_edges(self):
        # Unequal dimensions and separated cuts exercise mixed-radix enumeration.
        labels = ["ab", "bc", "cd", "da"]
        sizes = dict(a=2, b=3, c=2, d=4)
        rng = np.random.default_rng(493)
        arrays = [
            rng.normal(size=[sizes[i] for i in row])
            + 1j * rng.normal(size=[sizes[i] for i in row])
            for row in labels
        ]
        whole = ct.ContractionTree.from_path(
            labels, "", sizes, path=[(0, 1), (0, 1), (0, 1)]
        )
        sliced = whole.copy()
        for edge in "abd":
            sliced.remove_ind_(edge)
        coarser = sliced.restore_ind("b")
        for i in range(coarser.nslices):
            ids = slice_ids(sliced, coarser.slice_key(i))
            self.assertEqual(len(ids), 3)
            np.testing.assert_allclose(
                sum(sliced.contract_slice(arrays, j) for j in ids),
                coarser.contract_slice(arrays, i),
            )
        self.assertEqual(restore_plans(sliced, 1), [sliced])
        for restored in restore_plans(sliced, 1 << 20):
            np.testing.assert_allclose(
                restored.contract(arrays), np.einsum("ab,bc,cd,da->", *arrays)
            )

        # Projecting an output into a fixed sector doesn't introduce another
        # summation or change the mixed-radix order of the remaining cuts.
        projected = whole.remove_ind("a", project=1)
        projected.remove_ind_("d")
        self.assertEqual(slice_ids(projected, {"a": 0}), [])
        self.assertEqual(slice_ids(projected, {"a": 1}), [0, 1, 2, 3])
        with self.assertRaises(ValueError):
            slice_ids(projected, {"d": 4})

        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "plan.json"
            path.write_text(json.dumps(dict(path=whole.get_ssa_path(), cuts=["d"])))
            replay = load_plan(whole, path)
            self.assertEqual(replay.nslices, 4)
            np.testing.assert_allclose(replay.contract(arrays), whole.contract(arrays))

    def test_rejects_invalid_resume(self):
        header = dict(plan_hash="current", slices=2)
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "journal"
            for row in [
                dict(slice=1, amp=[0, 1]),
                dict(slice=0, amp=[0, float("nan")]),
            ]:
                path.write_text(f"{json.dumps(header)}\n{json.dumps(row)}\n")
                with self.assertRaises(ValueError):
                    read_prefix(path, header)
            path.write_text(json.dumps(header) + "\n")
            with self.assertRaises(ValueError):
                read_prefix(path, dict(plan_hash="other", slices=2))
