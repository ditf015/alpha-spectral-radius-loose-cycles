"""Independent formula checks and deliberate errors for the verifier."""

import unittest

from sympy import Rational, cancel

from endpoints import bridge, check_endpoints, path_value
from hypertrees import (
    Hypertree,
    differences,
    examples,
    interval_sign,
    strict_differences,
    t,
)


class Endpoints(unittest.TestCase):
    def test_path_and_cases(self):
        self.assertEqual(path_value(14), Rational(14, 15))
        values = list(check_endpoints().values())
        self.assertCountEqual(
            values, [2] * 4 + [1] * 8 + [Rational(63, 64)] * 2 + [Rational(125, 128)]
        )

    def test_orientation(self):
        self.assertEqual(bridge(0, (2, 2)), (Rational(9, 8), Rational(63, 64)))
        self.assertEqual(bridge(6, (1, 3)), (Rational(16, 15), 1))

    def test_cutoff_is_excluded(self):
        # z = 10/9 equals (q+2)/(q+1) at q = 8.
        with self.assertRaisesRegex(ValueError, "positivity"):
            bridge(8, (1, 4))


class Interval(unittest.TestCase):
    def test_open_endpoints(self):
        self.assertEqual(interval_sign((2 * t - 1) ** 3 / t), -1)
        self.assertEqual(interval_sign(t**2 / (1 - 2 * t)), 1)
        self.assertEqual(interval_sign(t - t), 0)

    def test_hidden_zero_and_pole(self):
        for exp in (2, -2):
            with self.subTest(exp=exp), self.assertRaisesRegex(ValueError, "interior"):
                interval_sign((101 * t - 17) ** exp)

    def test_inexact_input(self):
        with self.assertRaisesRegex(ValueError, "inexact"):
            interval_sign(t - 0.5)


class Incidences(unittest.TestCase):
    def test_shapes(self):
        for tree, (k, m, n) in zip(
            examples().values(), [(4, 6, 19), (4, 7, 22), (3, 6, 13), (3, 8, 17)]
        ):
            edges = tree.edges.values()
            vertices = set().union(*edges)
            leaves = sum(tree.k - len(e) for e in edges)
            self.assertEqual((tree.k, len(edges), len(vertices) + leaves), (k, m, n))

    def test_all_differences(self):
        u = 2 - t
        low, high = Rational(8, 9), Rational(10, 9)
        outer = low * t * u**2 - 1
        expected = {
            "H1": {
                "edge central": t**2 * u**3 - 1,
                "vertex v": -(1 - 2 * t) * (1 - t) / t,
            },
            "H2": {"edge left": high * t**2 * u**3 - 1, "edge right": outer},
            "H3": {"edge central": outer, "vertex v": 4 - 1 / t - low - t - 1 / u},
            "H4": {
                "edge left": outer,
                "edge right": outer,
                "edge middle": high**2 * t * u - 1,
            },
        }
        trees = examples()
        self.assertEqual(trees.keys(), expected.keys())
        count = 0
        for name, tree in trees.items():
            residuals = differences(tree)
            count += len(residuals)
            self.assertEqual(
                strict_differences(residuals).keys(), expected[name].keys()
            )
            for location, value in residuals.items():
                with self.subTest(tree=name, location=location):
                    self.assertEqual(cancel(value - expected[name].get(location, 0)), 0)
        self.assertEqual(count, 48)

    def test_swapping_two_labels_fails(self):
        tree = examples()["H2"]
        left, right = tree.edges["left"], tree.edges["right"]
        left["v"], right["v"] = right["v"], left["v"]
        values = differences(tree)
        # The vertex sum is unchanged but the three-non-leaf product now exceeds 1.
        self.assertEqual(values["vertex v"], 0)
        self.assertEqual(
            values["edge right"].subs(t, Rational(2, 5)), Rational(31, 225)
        )
        with self.assertRaises(ValueError):
            strict_differences(values)

    def test_invalid_incidence_graph(self):
        cycle = Hypertree(3, {e: {v: t for v in e} for e in ("ab", "bc", "ca")})
        with self.assertRaisesRegex(ValueError, "cycle"):
            differences(cycle)
        with self.assertRaisesRegex(ValueError, "disconnected"):
            differences(Hypertree(3, {"p": {"a": t}, "q": {"b": t}}))

    def test_strictness_is_required(self):
        with self.assertRaisesRegex(ValueError, "no strict"):
            strict_differences({"edge central": t - t})


if __name__ == "__main__":
    unittest.main()
