"""Research MPS with a register of qubits at each site and capped inter-site bonds."""
import cirq
import numpy as np

from approx_sample import Chain


def apply_bits(tensor, bit_count, offsets, gate):
    left, _, right = tensor.shape
    bits = tensor.reshape(left, *(2,) * bit_count, right)
    axes = tuple(offset + 1 for offset in offsets)
    front = tuple(range(len(axes)))
    moved = np.moveaxis(bits, axes, front)
    updated = (gate @ moved.reshape(1 << len(axes), -1)).reshape(moved.shape)
    return np.moveaxis(updated, front, axes).reshape(tensor.shape)


def pair_fits_split_work(left_extent, bond, right_extent, cap, *, allow_same_width=False):
    """Compare reduced SVD dimensions for a pair and two individual gates."""
    def cost(rank_bound):
        rows = min(left_extent, rank_bound)
        cols = min(right_extent, rank_bound)
        return rows * cols * min(rows, cols)

    next_bond = min(4 * bond, cap, left_extent, right_extent)
    # If the physical boundary already limits the short dimension of a
    # one-gate matrix, pairing can only increase the long dimension.
    if allow_same_width and min(left_extent, right_extent) <= 4 * bond:
        return True
    return cost(16 * bond) <= cost(4 * bond) + cost(4 * next_bond)


class StripMPS:
    """Cross-site two-wire gates must join neighbors in the chosen partition."""

    def __init__(self, groups, cap, *, kernel="reduced", bond_caps=None, observe_spectrum=None):
        if kernel not in ("reduced", "expanded"):
            raise ValueError("unknown inter-site update")
        self.kernel = kernel
        self.groups = [tuple(group) for group in groups]
        self.locations = {w: (i, j) for i, g in enumerate(self.groups) for j, w in enumerate(g)}
        if not self.groups or not all(self.groups) or len(self.locations) != sum(map(len, self.groups)):
            raise ValueError("sites must be nonempty and disjoint")
        if cap < 1:
            raise ValueError("bond cap must be positive")
        self.a = []
        for group in self.groups:
            tensor = np.zeros((1, 1 << len(group), 1), dtype=np.complex128)
            tensor[0, 0, 0] = 1.
            self.a.append(tensor)
        self.cap = cap
        self.bond_caps = tuple(bond_caps) if bond_caps is not None else (cap,) * (len(self.a) - 1)
        if len(self.bond_caps) != len(self.a) - 1 or any(k < 1 or k > cap for k in self.bond_caps):
            raise ValueError("supply one positive rank per bond, within cap")
        self.observe_spectrum = observe_spectrum
        self.center = 0
        self.splits = self.truncations = 0
        self.max_discarded_weight = 0.

    @property
    def storage_bytes(self):
        return sum(t.nbytes for t in self.a)

    def move_center(self, target):
        while self.center < target:
            i = self.center
            l, d, r = self.a[i].shape
            q, gauge = np.linalg.qr(self.a[i].reshape(l * d, r))
            self.a[i] = q.reshape(l, d, -1)
            self.a[i + 1] = np.tensordot(gauge, self.a[i + 1], axes=(1, 0))
            self.center += 1
        while self.center > target:
            i = self.center
            l, d, r = self.a[i].shape
            q, gauge = np.linalg.qr(self.a[i].reshape(l, d * r).T)
            self.a[i] = q.T.reshape(-1, d, r)
            self.a[i - 1] = self.a[i - 1] @ gauge.T
            self.center -= 1

    def retained_rank(self, i, s):
        if self.observe_spectrum is not None:
            self.observe_spectrum(i, s)
        keep = min(self.bond_caps[i], len(s))
        discarded = float(s[keep:] @ s[keep:])
        self.splits += 1
        self.truncations += int(discarded > 1e-14)
        self.max_discarded_weight = max(self.max_discarded_weight, discarded)
        return keep

    def cross_expanded(self, i, x, y, gate):
        self.move_center(i)
        left, right = self.a[i:i + 2]
        l, d, bond = left.shape
        _, e, r = right.shape
        # U = sum_(u,v) |u><v| x U[u,:,v,:]. Each summand contributes one
        # copy of the old bond; the expensive SVD is at most 4*bond square.
        blocks = gate.reshape(2, 2, 2, 2)
        terms = [(u, v, blocks[u, :, v, :]) for u in range(2) for v in range(2)
                 if np.any(blocks[u, :, v, :])]
        left_expanded = np.zeros((l, 1 << x, 2, d >> (x + 1), len(terms), bond), dtype=left.dtype)
        left_bits = left.reshape(l, 1 << x, 2, d >> (x + 1), bond)
        right_expanded = np.empty((len(terms), bond, e, r), dtype=right.dtype)
        for t, (u, v, block) in enumerate(terms):
            left_expanded[:, :, u, :, t, :] = left_bits[:, :, v, :, :]
            right_expanded[t] = apply_bits(right, len(self.groups[i + 1]), (y,), block)

        ql, rl = np.linalg.qr(left_expanded.reshape(l * d, -1))
        qr, rr = np.linalg.qr(right_expanded.reshape(-1, e * r).T)
        u, s, vh = np.linalg.svd(rl @ rr.T, full_matrices=False)
        keep = self.retained_rank(i, s)
        norm = np.linalg.norm(s[:keep])
        self.a[i] = (ql @ u[:, :keep]).reshape(l, d, keep)
        self.a[i + 1] = (((s[:keep] / norm)[:, None] * vh[:keep]) @ qr.T).reshape(keep, e, r)
        self.center = i + 1

    def cross_reduced(self, i, gates):
        # QR groups every spectator index on its own side. The gate touches
        # only the exposed bits, so the exterior Q factors are isometries
        # for the subsequent Schmidt decomposition.
        self.move_center(i)
        left, right = self.a[i:i + 2]
        l, d, bond = left.shape
        _, e, r = right.shape
        a = left.reshape(l, *(2,) * len(self.groups[i]), bond)
        b = right.reshape(bond, *(2,) * len(self.groups[i + 1]), r)
        k = len(gates)
        width = 1 << k
        left_axes = [x + 1 for x, _, _ in gates]
        right_axes = [y + 1 for _, y, _ in gates]
        exposed_left = tuple(range(a.ndim - 1 - k, a.ndim - 1))
        exposed_right = tuple(range(1, k + 1))
        a = np.moveaxis(a, left_axes, exposed_left)
        b = np.moveaxis(b, right_axes, exposed_right)
        ql, rl = np.linalg.qr(a.reshape(-1, width * bond))
        qr, rr = np.linalg.qr(b.reshape(width * bond, -1).T)
        nl, nr = ql.shape[1], qr.shape[1]
        pair = (rl.reshape(nl * width, bond) @ rr.T.reshape(bond, width * nr)).reshape(nl, width**2, nr)
        for j, (_, _, gate) in enumerate(gates):
            pair = apply_bits(pair, 2 * k, (j, k + j), gate)
        u, s, vh = np.linalg.svd(pair.reshape(nl * width, width * nr), full_matrices=False)
        keep = self.retained_rank(i, s)
        left_out = (ql @ u[:, :keep].reshape(nl, width * keep)).reshape(*a.shape[:-1], keep)
        weighted = (s[:keep] / np.linalg.norm(s[:keep]))[:, None] * vh[:keep]
        right_out = (weighted.reshape(keep * width, nr) @ qr.T).reshape(keep, *b.shape[1:])
        self.a[i] = np.moveaxis(left_out, exposed_left, left_axes).reshape(l, d, keep)
        self.a[i + 1] = np.moveaxis(right_out, exposed_right, right_axes).reshape(keep, e, r)
        self.center = i + 1

    def gate_batches(self, moment, schedule):
        # A Cirq Moment guarantees disjoint wires. A generic iterable may
        # contain dependencies, so preserve its given sequence.
        if schedule == "source" or not isinstance(moment, cirq.Moment):
            for op in moment:
                yield [op]
            return
        batches = []
        by_cut = {}
        for op in moment:
            sites = {self.locations[w][0] for w in op.qubits}
            if len(sites) != 2:
                batches.append([op])
                continue
            cut = tuple(sorted(sites))
            if cut not in by_cut:
                by_cut[cut] = []
                batches.append(by_cut[cut])
            by_cut[cut].append(op)
        stride = 2 if schedule in ("paired", "cost-paired", "rank-paired") else 1
        for batch in batches:
            for j in range(0, len(batch), stride):
                yield batch[j:j + stride]

    def evolve(self, moments, *, schedule="source"):
        if schedule not in ("source", "by-cut", "paired", "cost-paired", "rank-paired"):
            raise ValueError("unknown gate schedule")
        if schedule in ("paired", "cost-paired", "rank-paired") and self.kernel != "reduced":
            raise ValueError("paired updates need the reduced kernel")
        for moment in moments:
            for batch in self.gate_batches(moment, schedule):
                crossing = []
                for op in batch:
                    sites = [self.locations[w] for w in op.qubits]
                    if len(sites) not in (1, 2):
                        raise ValueError("only one- and two-wire gates supported")
                    gate = cirq.unitary(op)
                    i, x = sites[0]
                    if all(site == i for site, _ in sites):
                        bits = [bit for _, bit in sites]
                        self.a[i] = apply_bits(self.a[i], len(self.groups[i]), bits, gate)
                        continue
                    j, y = sites[1]
                    if abs(i - j) != 1:
                        raise ValueError("gate crosses non-neighboring sites")
                    if i > j:
                        i, x, y = j, y, x
                        gate = gate.reshape(2, 2, 2, 2).transpose(1, 0, 3, 2).reshape(4, 4)
                    crossing.append((x, y, gate))
                if crossing:
                    if schedule in ("cost-paired", "rank-paired") and len(crossing) == 2:
                        self.move_center(i)
                        left, right = self.a[i:i + 2]
                        if not pair_fits_split_work(left.shape[0] * left.shape[1], left.shape[2],
                                                    right.shape[1] * right.shape[2], self.bond_caps[i],
                                                    allow_same_width=schedule == "rank-paired"):
                            for gate in crossing:
                                self.cross_reduced(i, [gate])
                            continue
                    if self.kernel == "reduced":
                        self.cross_reduced(i, crossing)
                    else:
                        self.cross_expanded(i, *crossing[0])
        self.move_center(0)

    def round_bonds(self, target):
        """Compress an evolved state for readout in a left-to-right sweep."""
        if target < 1:
            raise ValueError("readout bond cap must be positive")
        for i in range(len(self.a) - 1):
            l, d, r = self.a[i].shape
            if r <= target:
                continue
            self.move_center(i)
            l, d, r = self.a[i].shape
            u, s, vh = np.linalg.svd(self.a[i].reshape(l * d, r), full_matrices=False)
            keep = min(target, len(s))
            self.a[i] = u[:, :keep].reshape(l, d, keep)
            transfer = (s[:keep] / np.linalg.norm(s[:keep]))[:, None] * vh[:keep]
            self.a[i + 1] = np.tensordot(transfer, self.a[i + 1], axes=(1, 0))
            self.center = i + 1
        self.move_center(0)

    def to_chain(self, wires):
        """Unpack with exact QR splits, keeping the represented state for readout."""
        if set(wires) != self.locations.keys() or len(wires) != len(self.locations):
            raise ValueError("wire list must cover the partition exactly once")
        self.move_center(0)
        chain = Chain(len(wires), self.cap)
        index = {w: i for i, w in enumerate(wires)}
        chain.wire_at = [index[w] for group in self.groups for w in group]
        chain.site_of = np.argsort(chain.wire_at).tolist()
        chain.a = []
        for tensor in self.a:
            tails = []
            rest = tensor
            l, d, r = rest.shape
            while d > 2:
                q, gauge = np.linalg.qr(rest.reshape(l * (d // 2), 2 * r).T)
                tails.append(q.T.reshape(-1, 2, r))
                r = len(gauge)
                d //= 2
                rest = gauge.T.reshape(l, d, r)
            chain.a.extend([rest, *reversed(tails)])
        return chain
