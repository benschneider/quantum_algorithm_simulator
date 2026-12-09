import unittest

import cirq
import numpy as np

from layout_schmidt import factored_vectors, factor_layout_certificate, overlap_with_factors, top_product_mass
from strip_mps import StripMPS
from strip_moving import regroup
from strip_width import half_matrices


class FactorLayoutTests(unittest.TestCase):
    def test_every_destination_and_routing_cut_matches_dense(self):
        q = cirq.LineQubit.range(7)
        groups = (q[:2], q[2:4], q[4:])
        state = StripMPS(groups, 8)
        # The first two strips form one entangled factor; the third is independent.
        circuit = cirq.Circuit(cirq.ry(.31)(q[0]), cirq.H.on_each(q[2], q[4], q[5]),
                               cirq.CNOT(q[0], q[2]), cirq.CNOT(q[2], q[1]),
                               cirq.ISWAP(q[1], q[3])**.43, cirq.CZ(q[5], q[4])**.66,
                               cirq.CNOT(q[5], q[6]))
        state.evolve(circuit)
        ref = circuit.final_state_vector(qubit_order=q, dtype=np.complex128).reshape((2,)*len(q))
        target = ((q[5], q[0]), (q[2],), (q[4], q[6], q[3]), (q[1],))
        result = factor_layout_certificate(state, target, 2, 1, include_route=True)
        self.assertEqual(result['factor_wires'], [4, 3])

        def mass(order, size, k):
            singulars = np.linalg.svd(ref.transpose([q.index(w) for w in order]).reshape(2**size, -1),
                                      compute_uv=False)
            return np.sum(singulars[:k]**2)

        desired = sum(target, ())
        dest_masses = [mass(desired, n, 2) for n in (2, 3, 6)]
        np.testing.assert_allclose(result['destination_cut_masses'], dest_masses, atol=1e-13, rtol=0)
        order = list(q)
        actual_route = []
        for i, w in enumerate(desired):
            for j in range(order.index(w) - 1, i - 1, -1):
                order[j], order[j+1] = order[j+1], order[j]
                actual_route.append(mass(order, j+1, 1))
        np.testing.assert_allclose(result['exchange_cut_masses'], actual_route, atol=1e-13, rtol=0)
        self.assertIsNone(factor_layout_certificate(state, target, 2, max_factor_wires=3))

    def test_many_balanced_factors_do_not_expand_all_products(self):
        self.assertEqual(top_product_mass([[.5,.5]]*53, 32), 32 * 2.**-53)

    def test_observed_overlap_with_reversed_factor(self):
        q = cirq.LineQubit.range(6)
        source = StripMPS((q[:2], q[2:4], q[4:]), 1)
        circ = cirq.Circuit(cirq.H.on_each(q[0], q[2], q[4]), cirq.rx(.61)(q[2]),
                            cirq.CNOT(q[0], q[1]), cirq.ISWAP(q[3],q[2])**.82,
                            cirq.CNOT(q[4],q[5]), cirq.ry(.73)(q[4]))
        source.evolve(circ)
        layout = ((q[1],q[2],q[5]),(q[3],q[0],q[4]))
        candidate, _ = regroup(source, layout, 1)
        result = overlap_with_factors(factored_vectors(source, 2), candidate)
        ideal = circ.final_state_vector(qubit_order=sum(layout, ()), dtype=np.complex128)
        dense = np.matmul(*half_matrices(candidate.a)).ravel()
        self.assertAlmostEqual(result["squared_overlap"], abs(np.vdot(ideal,dense))**2)
        self.assertLess(result["factor_residual_sum"], 1e-12)

    def test_invalid_target(self):
        a,b = cirq.LineQubit.range(2)
        state = StripMPS(((a,), (b,)), 4)
        with self.assertRaises(ValueError):
            factor_layout_certificate(state, ((a,a),), 1)
