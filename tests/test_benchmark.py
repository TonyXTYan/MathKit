import unittest
from math import cos, sin, sqrt

from python.benchmark import benchmark_solver, convergence_order, stability_response, symplectic_defect
from python.ode import rk4_step
from python.implicit import implicit_midpoint_step


class Benchmarks(unittest.TestCase):
    def test_response(self):
        self.assertAlmostEqual(stability_response(rk4_step, -100).gain, 4004901, delta=1e-8)
        self.assertAlmostEqual(stability_response(implicit_midpoint_step, 0, 2).imag, 1, delta=1e-11)
        self.assertAlmostEqual(symplectic_defect([[1, 2], [0, 1]]), 0)
        self.assertAlmostEqual(symplectic_defect([[2, 0], [0, 1]]), sqrt(2))
        with self.assertRaises(ValueError):
            convergence_order(0, 1)

    def test_report(self):
        def run(n):
            return benchmark_solver(rk4_step, lambda t, y: [y[1], -y[0]], 0, [1, 0], 1, n,
                                    [cos(1), -sin(1)], lambda y: [sum(z*z for z in y)], True)
        a, b = run(10), run(20)
        self.assertEqual(a.evaluations, 40)
        self.assertAlmostEqual(convergence_order(a.error, b.error), 4, delta=0.001)
        self.assertTrue(1e-8 < a.peak_drift[0] < 1e-6)
        self.assertTrue(1e-8 < a.reverse_error < 1e-6)
        zero = benchmark_solver(rk4_step, lambda t, y: [1], 1, [1], 0, 2, [0])
        self.assertIsNone(zero.relative_error)
