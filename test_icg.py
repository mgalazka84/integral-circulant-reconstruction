import itertools
import json
import random
import subprocess
import sys
import unittest
from pathlib import Path

from icg import InvalidSpectrum, Order
from verify import MobiusOracle, check_walks


class ReconstructionTests(unittest.TestCase):
    def test_promised_order_factor_recovery(self):
        for a, q, b in ((1, 3, 1), (2, 3, 12), (3, 5, 6), (6, 37, 8), (2, 101, 1)):
            family = Order.from_n(2**a * q**b)
            self.assertEqual((family.a, family.q, family.b), (a, q, b))
        with self.assertRaises(ValueError):
            Order.from_n(2**7)

    def test_cli_with_histogram_alone(self):
        script = Path(__file__).with_name("icg.py")
        for pairs, code, result in (([(0, 200)], 0, []),
                                    ([(-2, 1), (-1, 6), (1, 2), (2, 3)], 1, None),
                                    ([(0, 10), (1, False)], 1, None)):
            process = subprocess.run([sys.executable, str(script), "recover"],
                                     input=json.dumps({"spectrum": pairs}), text=True,
                                     capture_output=True)
            self.assertEqual(process.returncode, code, process.stderr)
            reply = json.loads(process.stdout)
            self.assertEqual(reply["realizable"], code == 0)
            self.assertEqual(reply.get("divisors"), result)

    def test_graph_walks_for_every_symbol_at_12_and_20(self):
        for q in (3, 5):
            family = Order(2, q, 1)
            oracle = MobiusOracle(2, q, 1)
            for flags in itertools.product((False, True), repeat=len(oracle.proper)):
                ds = [d for d, flag in zip(oracle.proper, flags) if flag]
                spectrum = oracle.forward(ds)
                check_walks(family.n, ds, spectrum)
                self.assertEqual(family.spectrum(ds), spectrum)
                self.assertEqual(family.recover(spectrum[::-1]), ds)

    def test_recognizer_on_small_candidate_histograms(self):
        family = Order(1, 3, 1)
        oracle = MobiusOracle(1, 3, 1)
        actual = {}
        for r in range(len(oracle.proper) + 1):
            for ds in itertools.combinations(oracle.proper, r):
                actual[tuple(oracle.forward(ds))] = list(ds)
        for values in itertools.combinations_with_replacement(range(-2, 3), 6):
            spectrum = tuple((x, len(list(group))) for x, group in itertools.groupby(values))
            if spectrum in actual:
                self.assertEqual(family.recover(spectrum), actual[spectrum])
            else:
                with self.assertRaises(InvalidSpectrum):
                    family.recover(spectrum)

    def test_collision_and_disconnected_graphs(self):
        order = Order(3, 5, 2)
        ds = [2, 5, 8, 20, 25, 50]
        expected = [(-29, 4), (-18, 2), (-9, 16), (-3, 40), (1, 120),
                    (7, 8), (11, 4), (16, 4), (46, 1), (86, 1)]
        self.assertEqual(order.spectrum(ds), expected)
        self.assertEqual(order.recover(expected), ds)
        for ds in ([], [100], [2, 4, 8], MobiusOracle(3, 5, 2).proper):
            self.assertEqual(order.recover(order.spectrum(ds)), ds)

    def test_malformed_and_nonrealizable_histograms(self):
        order = Order(2, 3, 1)
        for spectrum in ([], [(0, 11)], [(0, 6), (0, 6)], [(12, 12)],
                         [(0, -1), (1, 13)], [(False, 12)], [1],
                         [(-2, 1), (0, 10), (2, 1)]):
            with self.assertRaises(InvalidSpectrum):
                order.recover(spectrum)
        with self.assertRaises(ValueError):
            Order(3, 3, 4)

    def test_large_orders_by_direct_gcd_formula(self):
        rng = random.Random(20261206)
        for a, q, b in ((2, 3, 12), (5, 17, 7), (6, 37, 8)):
            family = Order(a, q, b)
            oracle = MobiusOracle(a, q, b)
            for _ in range(25):
                ds = [d for d in oracle.proper if rng.getrandbits(1)]
                self.assertEqual(family.recover(oracle.forward(ds)), ds)


if __name__ == "__main__":
    unittest.main()
