import math
import unittest

from python.implicit import (solve_linear, gradient, jacobian, hessian, newton_solve, backward_euler_step,
                             implicit_midpoint_step, trapezoidal_step, gauss_legendre4_step, radau_iia3_step,
                             bdf2_step)

METHODS = (backward_euler_step, implicit_midpoint_step, trapezoidal_step, gauss_legendre4_step,
           radau_iia3_step, bdf2_step)


class ImplicitTests(unittest.TestCase):
    def test_scaled_linear_system(self):
        x = solve_linear([[0, 2e-120], [1e120, 2e120]], [4e-120, 7e120])
        self.assertLess(math.dist(x, [3, 2]), 1e-14)
        for a in ([[1, 2], [2, 4]], [[0, 0], [1, 1]], [[1], [1, 2]], [[0, 1], [1, math.nan]]):
            self.assertRaises(ValueError, solve_linear, a, [1, 2])

    def test_centred_differences(self):
        def phi(x):
            return x[0]*x[1]**2
        self.assertLess(math.dist(gradient(phi, [2, 3]), [9, 12]), 1e-8)
        H = hessian(phi, [2, 3])
        self.assertLess(math.dist(H[0] + H[1], [0, 6, 6, 4]), 1e-6)
        J = jacobian(lambda x: [x[0]**2, x[0]**3], [2])
        self.assertLess(math.dist(J[0] + J[1], [4, 12]), 1e-8)
        self.assertRaises(ValueError, hessian, lambda x: math.inf, [0])

    def test_newton(self):
        def f(p):
            return [p[0]**2 + p[1] - 6, p[0] - p[1]]
        result = newton_solve(f, [1, 1])
        self.assertLessEqual(result.residual, 1e-12)
        self.assertLess(math.dist(result.root, [2, 2]), 1e-11)
        root = newton_solve(lambda x: [x[0]**2 - 2], [0.01]).root
        self.assertLess(abs(root[0] - math.sqrt(2)), 1e-11)
        self.assertRaises(ValueError, newton_solve, lambda x: [x[0]**2 + 1], [0])
        self.assertRaises(ValueError, newton_solve, f, [1, 1], max_iterations=1)

    def test_stiff_scalar_and_time_forcing(self):
        values = (1/101, -49/51, -49/51, 9412/10612, -194/10406, 2/203)
        for step, exact in zip(METHODS, values):
            for a in (1, 1e-20):
                extra = ([2*a],) if step is bdf2_step else ()
                x = step(lambda t, y: [-1000*y[0]], 0, [a], 0.1, *extra)
                self.assertLess(abs(x[0]/a - exact), 1e-10)
            prev = ([1],) if step is bdf2_step else ()
            x = step(lambda t, y: [2*t], 0, [0], -1, *prev)
            self.assertLess(abs(x[0] - (2 if step is backward_euler_step else 1)), 1e-10)
            self.assertEqual(step(self.fail, 0, [1], 0, *prev), [1])
            self.assertRaises(ValueError, step, lambda t, y: [], 0, [1], 1, *prev)
        self.assertRaises(ValueError, bdf2_step, lambda t, y: y, 0, [1], 1, [])

    def test_step_halving(self):
        def error(step, n):
            h = 1/n
            old, y = [math.exp(h)], [1]
            for i in range(n):
                extra = (old,) if step is bdf2_step else ()
                old, y = y, step(lambda t, x: [-x[0]], i*h, y, h, *extra)
            return abs(y[0] - math.exp(-1))
        for step, order in zip(METHODS, (1, 2, 2, 4, 3, 2)):
            self.assertLess(abs(error(step, 8)/error(step, 16)/2**order - 1), 0.04)

    def test_field_evaluation_counts(self):
        # One update from s stages in two dimensions costs s(1 + 4s + 1)
        # calls plus any initial or final slopes outside the Newton solve.
        for step, expected in zip(METHODS, (6, 7, 7, 22, 20, 6)):
            calls = 0

            def field(t, y):
                nonlocal calls
                calls += 1
                return [y[1], -y[0]]

            extra = ([1, 1/128],) if step is bdf2_step else ()
            step(field, 0, [1, 0], 1/128, *extra)
            self.assertEqual(calls, expected)
