"""Differential checks of the serialized Ry frames before Rust binding."""

import unittest

import numpy as np

from angle_workspace import AngleWorkspace
from pair_orbitals import branch_angles


class FrameTests(unittest.TestCase):
    def test_repeated_updates(self):
        rng = np.random.default_rng(311)
        for length in (2, 3, 4, 7, 16, 31, 65, 784, 1024, 3600, 4096, 16383):
            workspace = AngleWorkspace(length)
            initial = rng.standard_normal(length)
            sparse = np.zeros(length)
            sparse[::73] = initial[::73]
            signed_zeros = np.copysign(np.zeros(length), initial)
            for vector in (
                initial,
                initial[::-1],
                sparse,
                signed_zeros,
                np.ldexp(initial, rng.integers(-400, 400, length)),
                initial,
            ):
                with self.subTest(length=length):
                    padded = np.pad(vector, (0, workspace.padded.size - length))
                    expected = np.concatenate(list(branch_angles(padded))).astype("<f8")
                    actual = workspace.frame(vector)
                    self.assertIs(actual.obj, workspace.angles)
                    np.testing.assert_array_equal(
                        np.frombuffer(actual, "<u8"), expected.view("<u8")
                    )

    def test_invalid_frame_preserves_last_update(self):
        with self.assertRaises(ValueError):
            AngleWorkspace(1)
        workspace = AngleWorkspace(3)
        frame = workspace.frame(np.arange(3.0))
        saved = bytes(frame)
        for wrong in (np.ones(4), np.ones((1, 3)), np.ones(3, dtype=np.complex128)):
            with self.assertRaises(ValueError):
                workspace.frame(wrong)
            self.assertEqual(bytes(frame), saved)


if __name__ == "__main__":
    unittest.main()
