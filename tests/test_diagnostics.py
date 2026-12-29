import unittest
from math import log, log2

from python.diagnostics import lyapunov, detect_period, bifurcation_sweep, poincare_section, recurrence_stats


class Diagnostics(unittest.TestCase):
    def test_growth(self):
        g = lyapunov(lambda x: [2*x[0]], lambda x, u: [2*u[0]], [0], [3], 1200, 2, 3)
        self.assertAlmostEqual(g.exponent, log(2)/2, delta=1e-12)
        self.assertEqual(g.direction, [1])
        with self.assertRaises(ValueError):
            lyapunov(lambda x: x, lambda x, u: [0], [1], [1], 1)

    def test_sweep(self):
        rows = bifurcation_sweep(lambda p, x: p*x*(1-x), [2.9, 3.2, 3.5], 0.2, 1000, 48)
        self.assertEqual([detect_period(row, 16, 1e-8) for row in rows], [1, 2, 4])
        self.assertEqual(detect_period([1, 2, 1, 2], 2, 0), 0)

    def test_sections_and_recurrence(self):
        hits = poincare_section([[-1, 0], [0, 1], [1, 2], [-1, 4]], 0, 0, 0)
        self.assertEqual(hits, [[0, 1], [0, 3]])
        r = recurrence_stats([[0], [1], [2], [3]], 1, 2)
        self.assertEqual(r[:3], (6, 3, 5))
        self.assertAlmostEqual(r.dimension, log2(5/3), delta=1e-12)
        self.assertIsNone(recurrence_stats([[0], [1], [2], [3]], 1, 2, 1).dimension)
