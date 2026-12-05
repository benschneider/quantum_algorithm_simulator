"""Reusable frame of conditional Ry angles for a real trial vector."""

import numpy as np


class AngleWorkspace:
    def __init__(self, length):
        if length < 2:
            raise ValueError("expected at least two amplitudes")
        size = 1 << (length - 1).bit_length()
        self.padded = np.zeros(size)
        self.target = self.padded[:length]
        self.squares = np.empty(size)
        pairs = np.empty((size - 1, 2))
        self.internal = pairs[: size // 2 - 1]
        self.leaves = pairs[size // 2 - 1 :].reshape(-1)
        self.left, self.right = pairs.T
        self.angles = np.empty(size - 1, dtype="<f8")
        self.layers = []
        count = 1
        while count < size // 2:
            self.layers.append(
                (
                    self.squares.reshape(count, 2, -1),
                    pairs[count - 1 : 2 * count - 1],
                )
            )
            count *= 2

    def frame(self, vector):
        """Return a borrowed frame, valid until the next call on this worker."""
        if vector.shape != self.target.shape or vector.dtype != np.float64:
            raise ValueError("expected a real float64 vector of the planned length")
        self.target[:] = vector
        np.square(self.padded, out=self.squares)
        # Preserve the contiguous reduction used by norm(axis=2) at each level.
        # Adding child norms would reassociate the sums.
        for layer, out in self.layers:
            np.add.reduce(layer, axis=2, out=out)
        np.sqrt(self.internal, out=self.internal)
        self.leaves[:] = self.padded
        np.arctan2(self.right, self.left, out=self.angles)
        self.angles *= 2
        return memoryview(self.angles).cast("B")
