import unittest
from math import cosh, exp, hypot, inf, log, nan

from python.symplectic import (
    symplectic_euler_kick_step, symplectic_euler_drift_step, velocity_verlet_step,
    position_verlet_step, ruth3_step, yoshida4_step, yoshida6_step,
)

METHODS = [
    (symplectic_euler_kick_step, 1, 0.04), (symplectic_euler_drift_step, 1, 0.04),
    (velocity_verlet_step, 2, 5e-4), (position_verlet_step, 2, 5e-4),
    (ruth3_step, 3, 6e-6), (yoshida4_step, 4, 5e-7), (yoshida6_step, 6, 3e-10),
]


class SymplecticTests(unittest.TestCase):
    def test_orderings(self):
        for step, q, p in [
            (symplectic_euler_kick_step, 0.96, -0.2), (symplectic_euler_drift_step, 1, -0.2),
            (velocity_verlet_step, 0.98, -0.198), (position_verlet_step, 0.98, -0.2),
        ]:
            state = step(lambda z: z, lambda z: [-z[0]], [1], [0], 0.2)
            self.assertAlmostEqual(state.q[0], q, delta=1e-13)
            self.assertAlmostEqual(state.p[0], p, delta=1e-13)

    def test_orders(self):
        # H = exp(p) + exp(q), q = t − log(cosh t), p = −t − log(cosh t).
        def error(step, n):
            q, p = [0], [0]
            for _ in range(n):
                q, p = step(lambda z: [exp(z[0])], lambda z: [-exp(z[0])], q, p, 1/n)
            a = log(cosh(1))
            return hypot(q[0] - (1-a), p[0] - (-1-a))

        for step, order, bound in METHODS:
            fine = error(step, 20)
            self.assertLess(fine, bound)
            self.assertAlmostEqual(error(step, 10)/fine/2**order, 1, delta=0.03)

    def test_reversibility(self):
        def kick(q):
            return [-q[0]**3, -q[1]**3]

        for step in (velocity_verlet_step, position_verlet_step, yoshida4_step, yoshida6_step):
            q, p = (1, 2), (0.3, 0.5)
            state = step(list, kick, q, p, 0.1)
            back = step(list, kick, state.q, state.p, -0.1)
            for a, b in zip(q+p, back.q+back.p):
                self.assertAlmostEqual(a, b, delta=1e-13)

    def test_zero_and_invalid(self):
        for step, _, _ in METHODS:
            self.assertEqual(step(self.fail, self.fail, [1], [0], 0), ([1], [0]))
            self.assertRaises(ValueError, step, list, list, [], [], 0)
            self.assertRaises(ValueError, step, list, list, [0], [1, 2], 0)
            self.assertRaises(ValueError, step, list, list, [nan], [1], 0)
            self.assertRaises(ValueError, step, list, list, [0], [1], inf)
            self.assertRaises(ValueError, step, list, lambda z: [], [0], [1], 0.1)
            self.assertRaises(ValueError, step, lambda z: [nan], list, [0], [1], 0.1)
            self.assertRaises(ValueError, step, list, list, [1e308], [1e308], 10)
