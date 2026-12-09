"""Compare full-depth MPS states on Pan and Zhang's 21-open-wire slice."""
import argparse
import hashlib
import json
import platform
import resource
import sys
import tarfile
from pathlib import Path

import cirq
import numpy as np

from approx_sample import Chain
from depth_reference import DIGEST, load_circuit


REVISION = '0fa882fcece3b0569753df1304594972c4b3ae4a'
ARCHIVE_SHA256 = 'b54c6dad4df3573ce635d7254d349d627a300e84c727df00f77d379237447cd1'
OPEN = (11, 12, 13, 19, 20, 21, 22, 23, 28, 29, 30, 31, 32, 37, 38, 39, 40, 41, 44, 45, 46)
WIDTH = 53


def reference(path):
    with path.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != ARCHIVE_SHA256:
            raise ValueError('Archive digest differs from the pinned release')
    indices = np.arange(2**len(OPEN), dtype=np.int64)
    labels = np.zeros_like(indices)
    for i, wire in enumerate(OPEN):
        labels |= ((indices >> (len(OPEN) - i - 1)) & 1) << (WIDTH - wire - 1)
    amplitudes = np.empty(len(labels), dtype=np.complex128)
    with tarfile.open(path, 'r|bz2') as archive:
        member = archive.next()
        if member is None or member.name != 'probs.txt' or not member.isfile():
            raise ValueError('Expected a regular probs.txt member')
        rows = archive.extractfile(member)
        for i, expected in enumerate(labels):
            bits, value = rows.readline().split()
            if len(bits) != WIDTH or int(bits, 2) != expected or bits.strip(b'01'):
                raise ValueError(f'Unexpected bitstring at row {i + 1}')
            amplitudes[i] = complex(value.decode('ascii'))
        if rows.read(1) or archive.next() or not np.isfinite(amplitudes).all():
            raise ValueError('Unexpected trailing data or nonfinite amplitude')
    return amplitudes


def subspace(chain):
    """Split at half the open sites and join the two small boundary matrices."""
    open_sites = [site for site, wire in enumerate(chain.wire_at) if wire in OPEN]
    split = open_sites[len(open_sites) // 2]
    left = np.ones((1, 1), dtype=np.complex128)
    right = left.copy()
    for i in range(split):
        a = chain.a[i]
        if chain.wire_at[i] in OPEN:
            left = (left @ a.reshape(len(a), -1)).reshape(-1, a.shape[-1])
        else:
            left = left @ a[:, 0, :]
    for i in reversed(range(split, len(chain.a))):
        a = chain.a[i]
        if chain.wire_at[i] in OPEN:
            right = (a.reshape(-1, a.shape[-1]) @ right).reshape(len(a), -1)
        else:
            right = a[:, 0, :] @ right
    order = [chain.wire_at[i] for i in open_sites]
    state = (left @ right).reshape((2,) * len(OPEN)).transpose([order.index(w) for w in OPEN]).ravel()
    # Independent full-string contractions check phase, wire order and fixed bits.
    for index in [0, len(state) - 1, 0x125E6B, 0xE2A13] + [1 << i for i in range(len(OPEN))]:
        bits = dict(zip(OPEN, format(index, f'0{len(OPEN)}b')))
        vector = np.ones(1, dtype=np.complex128)
        for wire, a in zip(chain.wire_at, chain.a):
            vector = vector @ a[:, int(bits.get(wire, '0')), :]
        np.testing.assert_allclose(state[index], vector[0], rtol=1e-10, atol=1e-21)
    # Summing Born weights as transfer matrices checks the entire enumerated mass.
    density = np.ones((1, 1), dtype=np.complex128)
    for wire, a in zip(chain.wire_at, chain.a):
        branches = (0, 1) if wire in OPEN else (0,)
        density = sum(a[:, b, :].conj().T @ density @ a[:, b, :] for b in branches)
    np.testing.assert_allclose(np.vdot(state, state), density.item(), rtol=1e-12, atol=0.)
    return state


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('archive', type=Path)
    args = parser.parse_args()
    wires, moments = load_circuit(args.source)
    amplitudes = reference(args.archive)
    p = np.abs(amplitudes)**2
    p_mass = p.sum()
    p /= p_mass
    results = {}
    for routing in ('restore', 'retain', 'planned'):
        chain = Chain(len(wires), 32, routing)
        counts = chain.evolve(wires, moments)
        state = subspace(chain)
        q = np.abs(state)**2
        q_mass = q.sum()
        q /= q_mass
        overlap = np.vdot(amplitudes, state) / np.sqrt(p_mass * q_mass)
        results[routing] = {
            'routing_swaps': chain.routing_swaps,
            'mps_slice_mass': q_mass,
            'conditional_expected_linear_xeb': len(p) * (p @ q) - 1,
            'conditional_probability_pearson_r': np.corrcoef(p, q)[0, 1],
            'conditional_overlap_real': overlap.real,
            'conditional_overlap_imag': overlap.imag,
            'conditional_squared_state_overlap': abs(overlap)**2,
        }
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps({
        'source_sha256': DIGEST, 'reference_git_revision': REVISION, 'reference_archive_sha256': ARCHIVE_SHA256,
        'qubits': len(wires), 'moments': len(moments), 'one_wire_gates': counts[0], 'two_wire_gates': counts[1],
        'open_wires_zero_based_q0_first': OPEN, 'remaining_wires_fixed_to': 0, 'configurations_checked': len(p),
        'reference_slice_mass': p_mass, 'reference_conditional_self_linear_xeb': len(p) * (p @ p) - 1,
        'bond_cap': 32, 'results': results, 'full_distribution_xeb': None,
        'peak_process_rss_bytes': rss if sys.platform == 'darwin' else rss * 1024,
        'python': platform.python_version(), 'numpy': np.__version__, 'cirq': cirq.__version__,
    }, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
