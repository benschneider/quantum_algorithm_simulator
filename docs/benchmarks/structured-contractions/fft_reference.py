"""Bare two-FFT control. Includes diagonal multiplication and gathering requested entries."""

import csv
import os
from pathlib import Path
import sys
import time

for name in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


def run(cases, dest):
    with dest.open("w", newline="") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(
            [
                "wires",
                "intervals",
                "support",
                "outputs",
                "trial",
                "fft_ms",
                "max_direct_error",
            ]
        )
        for wires, intervals, support, count in cases:
            n = 1 << wires
            inputs = np.arange(support)
            src = (193 * inputs + 7) % n
            state = np.zeros(n, dtype=np.complex128)
            state[src] = np.array([1, 1j, -1, -1j])[
                (inputs ^ (inputs >> 2)) % 4
            ] / np.sqrt(support)
            query = (16381 * np.arange(count) + 17) % n
            if count < n:
                query[:3] = [n - 7, n - 6, n - 8]
            step = np.arange(n) >> (wires - 1)
            diagonal = (1 - 2 * step).astype(np.complex128)
            if intervals == 8:
                diagonal[((np.arange(n) >> (wires - 3)) & 1) != 0] *= np.exp(
                    1j * np.pi / 4
                )
            # Independent explicit sum of the geometric series from the constant diagonal intervals.
            blocks = diagonal[:: n // intervals]
            jump_fft = np.fft.ifft(blocks - np.roll(blocks, 1)) * intervals
            check = []
            for y in query[: min(count, 64)]:
                t = (y + src) % n
                signed = np.where(t > n // 2, t - n, t)
                coeff = np.full(support, np.mean(blocks), dtype=np.complex128)
                mask = t != 0
                coeff[mask] = jump_fft[t[mask] % intervals] / (
                    -n * np.expm1(2j * np.pi * signed[mask] / n)
                )
                check.append(coeff @ state[src])
            for trial in range(8):
                start = time.perf_counter_ns()
                out = np.fft.ifft(
                    diagonal * np.fft.ifft(state, norm="ortho"), norm="ortho"
                )[query]
                ms = (time.perf_counter_ns() - start) / 1e6
                err = np.max(np.abs(check - out[: len(check)]))
                assert err < 1e-12
                if trial:
                    writer.writerow([wires, intervals, support, count, trial, ms, err])


if __name__ == "__main__":
    with Path(sys.argv[1]).open() as f:
        cases = dict.fromkeys(
            tuple(int(r[k]) for k in ["wires", "intervals", "support", "outputs"])
            for r in csv.DictReader(f)
        )
    run(cases, Path(sys.argv[2]))
