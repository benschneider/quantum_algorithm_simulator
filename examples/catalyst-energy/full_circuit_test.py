"""Independent small-state checks of fermion signs, controlled gates and QPE readout."""

import json
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from full_circuit import (
    RECIPE_FORMAT,
    PAIR_FORMAT,
    read_pair,
    pair_roles,
    pair_circuit,
    pair_decode,
    stream_json,
    Plan,
    circuit,
    controlled_word,
    decode,
    digest,
    paulis,
    plan,
    power_window,
    read_power_window,
    write_power_stream,
    read_recipe,
    stages,
)


def word_matrix(x, z, n):
    matrix = np.zeros((1 << n, 1 << n), complex)
    for i in range(1 << n):
        matrix[i ^ x, i] = 1j ** (x & z).bit_count() * (-1) ** (z & i).bit_count()
    return matrix


def simulate(gates, n, initial):
    state = initial.copy()
    addresses = np.arange(1 << n)
    for op in gates:
        q, *more = op["qubits"]
        bit = 1 << q
        one = addresses[(addresses & bit) != 0]
        zero = one ^ bit
        name = op["id"]
        if name == "H":
            state[zero], state[one] = (
                (state[zero] + state[one]) / np.sqrt(2),
                (state[zero] - state[one]) / np.sqrt(2),
            )
        elif name == "X":
            state[zero], state[one] = state[one], state[zero]
        elif name in ("ZPow", "CZPow"):
            if more:
                one = one[one & (1 << more[0]) != 0]
            state[one] *= np.exp(1j * np.pi * op["params"][0])
        elif name == "SWAP":
            b = 1 << more[0]
            a = one[one & b == 0]
            state[a], state[a ^ bit ^ b] = state[a ^ bit ^ b], state[a]
        elif name == "CX":
            state[one] = state[one ^ (1 << more[0])]
        else:
            raise ValueError(name)
    return state


class TestCircuit(unittest.TestCase):
    def test_stream_pages_preserve_order_and_short_final_page(self):
        gates = [{"id": "ZPow", "qubits": [0], "params": [i / 16]} for i in range(11)]
        out = StringIO()
        write_power_stream(out, iter(gates), page_size=4)
        pages = [json.loads(line) for line in out.getvalue().splitlines()]
        self.assertEqual([len(p) for p in pages], [4, 4, 3])
        self.assertEqual([gate for page in pages for gate in page], gates)

    def test_controlled_paulis(self):
        rng = np.random.default_rng(7)
        initial = rng.normal(size=16) + 1j * rng.normal(size=16)
        theta = -0.378
        for x in range(8):
            for z in range(8):
                p = word_matrix(x, z, 3)
                actual = simulate(controlled_word(0, 1, x, z, theta), 4, initial)
                expected = initial.copy()
                expected[1::2] = (
                    np.cos(theta) * np.eye(8) + 1j * np.sin(theta) * p
                ) @ initial[1::2]
                np.testing.assert_allclose(actual, expected, atol=1e-12)

    def test_fcidump_spin_and_index_convention(self):
        # Independently build a many-body Hamiltonian from literal annihilation matrices.
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "test.FCIDUMP"
            path.write_text(
                "&FCI NORB=2,NELEC=2,MS2=0,\n&END\n"
                ".3 2 1 0 0\n.7 1 1 1 1\n.2 2 1 2 1\n-.4 2 1 1 1\n8 0 0 0 0\n"
            )
            actual = sum(a * word_matrix(x, z, 4) for x, z, a in paulis(path))
        ann = np.zeros((4, 16, 16))
        for q in range(4):
            for i in range(16):
                if i & (1 << q):
                    ann[q, i ^ (1 << q), i] = (-1) ** (i & ((1 << q) - 1)).bit_count()
        expected = np.zeros((16, 16))
        for s in (0, 2):
            for p, q in ((0, 1), (1, 0)):
                expected += 0.3 * ann[p + s].T @ ann[q + s]
            for spin in (0, 2):
                for p, q, r, a in np.ndindex((2, 2, 2, 2)):
                    if p == q == r == a == 0:
                        g = 0.7
                    elif p + q == r + a == 1:
                        g = 0.2
                    elif p + q + r + a == 1:
                        g = -0.4
                    else:
                        continue
                    expected += (
                        g
                        / 2
                        * ann[p + s].T
                        @ ann[r + spin].T
                        @ ann[a + spin]
                        @ ann[q + s]
                    )
        np.testing.assert_allclose(actual, expected, atol=1e-12)

    def test_published_operators_against_determinant_action(self):
        from sector_sweep import read_integrals, sector_matrix

        for name in ("II", "II-III"):
            path = Path(__file__).parent / "inputs" / f"{name}-highCD-cas6-fb-8e6o.txt"
            n, occupied, _, _, _, h, eri = read_integrals(path, exact=True)
            dets = [
                a | b << n
                for a in range(1 << n)
                if a.bit_count() == occupied
                for b in range(1 << n)
                if b.bit_count() == occupied
            ]
            address = {det: i for i, det in enumerate(dets)}
            words = {}
            for x, z, coeff in paulis(path):
                words[x, z] = words.get((x, z), 0.0) + coeff
            matrix = np.zeros((len(dets), len(dets)))
            for (x, z), coeff in words.items():
                factor = coeff * (1j ** (x & z).bit_count()).real
                for i, det in enumerate(dets):
                    j = address.get(det ^ x)
                    if j is not None:
                        matrix[j, i] += factor * (-1) ** (det & z).bit_count()
            reference = sector_matrix(h, eri, occupied)
            np.testing.assert_allclose(matrix, reference, rtol=0, atol=1e-10)

    def test_complete_recipe_executes_and_checks_source_and_schedule(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            path = directory / "one.FCIDUMP"
            path.write_text(
                "&FCI NORB=1,NELEC=1,MS2=1,\n&END\n-.25 1 1 0 0\n-9 0 0 0 0\n"
            )
            p = plan(path, 0.25)
            recipe = dict(
                format=RECIPE_FORMAT,
                source=dict(file=path.name, sha256=digest(path)),
                precision_Ha=0.25,
                plan=vars(p),
                stages=stages(p),
                decoder="signed_clock_plus_core",
            )
            document = directory / "one.qpe.json"
            document.write_text(json.dumps(recipe))
            bound_path, loaded, program = read_recipe(document, directory)
            initial = np.eye(1, 1 << p.wires, dtype=complex).ravel()
            final = simulate(
                circuit(bound_path, loaded, program), loaded.wires, initial
            )
            histogram = (abs(final.reshape(-1, 1 << p.bits)) ** 2).sum(axis=0)
            index = int(histogram.argmax())
            self.assertAlmostEqual(histogram[index], 1.0)
            self.assertAlmostEqual(decode(loaded, index), -9.25)
            recipe["stages"].pop()
            document.write_text(json.dumps(recipe))
            with self.assertRaisesRegex(ValueError, "stages"):
                read_recipe(document, directory)
            path.write_text(path.read_text().replace("-.25", "-.24"))
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                read_recipe(document, directory)

    def test_full_templates_pin_the_published_pair_and_all_clock_powers(self):
        from fetch import MEMBERS

        folder = (
            Path(__file__).resolve().parents[2]
            / "crates/quantsim_core/src/circuits/catalyst_data"
        )
        barrier = json.loads((folder / "ruthenium_barrier_full.qpe.json").read_text())
        self.assertEqual(barrier["format"], PAIR_FORMAT)
        self.assertEqual(barrier["wires"], 310)
        self.assertEqual(
            [part["wire_offset"] for part in barrier["components"]], [0, 152]
        )
        for part in barrier["components"]:
            self.assertEqual(digest(folder / part["file"]), part["sha256"])
        for name, expected_file, wires in [
            ("ii", "II-highCD-cas6-fb-70e64o.txt", 152),
            ("ii_iii", "II-III-highCD-cas6-fb-74e65o.txt", 158),
        ]:
            doc = json.loads((folder / f"ruthenium_{name}_full.qpe.json").read_text())
            self.assertEqual(doc["source"]["file"], expected_file)
            self.assertEqual(doc["source"]["sha256"], MEMBERS[expected_file][2])
            self.assertEqual(doc["format"], RECIPE_FORMAT)
            self.assertEqual(doc["decoder"], "signed_clock_plus_core")
            parsed = Plan(**doc["plan"])
            self.assertEqual(parsed.wires, wires)
            self.assertEqual(doc["stages"], stages(parsed))

    def test_complete_barrier_circuit_measures_both_clocks_and_subtracts_energies(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            pair = dict(
                format=PAIR_FORMAT,
                wires=10,
                precision_Ha=1.0,
                schedule="round_robin_primitives",
                decoder="transition_minus_intermediate_Ha",
                components=[],
            )
            for i, (name, orbital, core) in enumerate(
                [("intermediate", -0.25, -9), ("transition_state", 0.25, -8)]
            ):
                source = directory / f"{name}.FCIDUMP"
                source.write_text(
                    f"&FCI NORB=1,NELEC=1,MS2=1,\n&END\n{orbital} 1 1 0 0\n{core} 0 0 0 0\n"
                )
                p = plan(source, 0.5)
                descriptor = directory / f"{name}.qpe.json"
                descriptor.write_text(
                    json.dumps(
                        dict(
                            format=RECIPE_FORMAT,
                            source=dict(file=source.name, sha256=digest(source)),
                            precision_Ha=0.5,
                            plan=vars(p),
                            stages=stages(p),
                            decoder="signed_clock_plus_core",
                        )
                    )
                )
                pair["components"].append(
                    dict(
                        role=name,
                        file=descriptor.name,
                        sha256=digest(descriptor),
                        wire_offset=5 * i,
                    )
                )
            document = directory / "pair.qpe.json"
            document.write_text(json.dumps(pair))
            branches = read_pair(document, directory, json.loads(document.read_text()))
            roles = pair_roles(branches)
            self.assertEqual(roles, (["ancilla"] * 3 + ["data"] * 2) * 2)
            stream = StringIO()
            stream_json(stream, roles, pair_circuit(branches))
            expanded = json.loads(stream.getvalue())
            self.assertEqual(expanded["num_qubits"], 10)
            self.assertEqual(expanded["qubit_roles"], roles)
            gates = [col[0] for col in expanded["steps"]]
            self.assertEqual([g["qubits"] for g in gates[:2]], [[3], [8]])
            final = simulate(gates, 10, np.eye(1, 1024, dtype=complex).ravel())
            address = int((abs(final) ** 2).argmax())
            self.assertAlmostEqual(abs(final[address]) ** 2, 1.0)
            outcomes = [address & 7, (address >> 5) & 7]
            self.assertEqual(outcomes, [7, 1])
            result = pair_decode(branches, outcomes)
            self.assertAlmostEqual(result["intermediate_Ha"], -9.25)
            self.assertAlmostEqual(result["transition_state_Ha"], -7.75)
            self.assertAlmostEqual(result["electronic_barrier_Ha"], 1.5)
            descriptor.write_text(descriptor.read_text() + " ")
            with self.assertRaisesRegex(ValueError, "component SHA-256"):
                read_pair(document, directory, pair)

    def test_primitive_windows_match_serial_gates_and_wrap_whole_sweeps(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "small.FCIDUMP"
            path.write_text(
                "&FCI NORB=3,NELEC=2,MS2=0,\n&END\n"
                "-.25 1 1 0 0\n.75 3 1 0 0\n.5 2 1 3 2\n-9 0 0 0 0\n"
            )
            p = plan(path, 0.001, bits=3, slices=1)
            control = 2
            stage = {"operation": "controlled_evolution", "sweeps": 1, "control": control}
            sweep = list(circuit(path, p, [stage]))
            size = len(sweep)
            expected = sweep * 4
            for start, count in [(0, 24), (size // 2, 51), (size - 7, 19),
                                 (2 * size, size + 3), (4 * size - 1, 1)]:
                self.assertEqual(list(power_window(path, p, size, control, start, count)),
                                 expected[start:start + count])
            for args in [(-1, 0, 1), (3, 0, 1), (1, -1, 1), (1, 0, 0),
                         (control, len(expected), 1)]:
                with self.assertRaises(ValueError):
                    list(power_window(path, p, size, *args))
            with self.assertRaisesRegex(ValueError, "pinned"):
                read_power_window(path, path.parent, 0, 0, 1)

    def test_window_verifies_the_geometry_and_input_before_emitting(self):
        folder = Path(__file__).resolve().parents[2] / "crates/quantsim_core/src/circuits/catalyst_data"
        first = folder / "ruthenium_ii_full.qpe.json"
        second = folder / "ruthenium_ii_iii_full.qpe.json"
        with TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            swapped = tmp / second.name
            swapped.write_bytes(first.read_bytes())
            with self.assertRaisesRegex(ValueError, "pinned"):
                read_power_window(swapped, tmp, 0, 0, 1)
            with self.assertRaisesRegex(ValueError, "Missing"):
                read_power_window(first, tmp, 0, 0, 1)
            (tmp / json.loads(first.read_text())["source"]["file"]).write_bytes(b"wrong")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                read_power_window(first, tmp, 0, 0, 1)

    def test_end_to_end_qpe(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "one.FCIDUMP"
            path.write_text(
                "&FCI NORB=1,NELEC=1,MS2=1,\n&END\n-.25 1 1 0 0\n-9 0 0 0 0\n"
            )
            p = plan(path, 0.001, bits=3, slices=1)
            initial = np.eye(1, 1 << p.wires, dtype=complex).ravel()
            final = simulate(circuit(path, p), p.wires, initial)
        histogram = (abs(final.reshape(-1, 1 << p.bits)) ** 2).sum(axis=0)
        # Negative phase -1/8 wraps to bin seven.
        expected = np.eye(8)[7]
        np.testing.assert_allclose(histogram, expected, atol=1e-12)
        self.assertAlmostEqual(p.constant - 2 * np.pi / (8 * p.time), -9.25)


if __name__ == "__main__":
    unittest.main()
