import math
import unittest

from python.adaptive import euler_step, heun_step, ralston_step, integrate_adaptive

METHODS = {"dopri5": 1/600, "rkf45": 1/2080, "bs": 1/720 + 1/8640}


def field(t, y):
    return [y[1], t-y[0]]


class ExplicitTests(unittest.TestCase):
    def test_fixed_forcing(self):
        for step, value in [(euler_step, 0), (heun_step, 1/2), (ralston_step, 1/3)]:
            self.assertLess(math.dist(step(lambda t, y: [t*t, 2], 0, [0, 0], 1), [value, 2]), 1e-15)
            self.assertEqual(step(self.fail, 0, [1], 0), [1])
            self.assertRaises(ValueError, step, lambda t, y: [], 0, [1], 1)
            self.assertRaises(ValueError, step, field, 1e30, [1, 0], 1)

    def test_amplification(self):
        # Stability polynomials evaluated at one, checked in symbolic/adaptive.py.
        for method, tail in METHODS.items():
            r = integrate_adaptive(lambda t, y: y, 0, [1], 1, method=method, atol=1, rtol=0)
            self.assertEqual((r.accepted, r.rejected), (1, 0))
            self.assertLess(abs(r.state[0] - (163/60 + tail)), 3e-15)

    def test_driven_oscillator(self):
        s, c = math.sin(1), math.cos(1)
        for method in METHODS:
            opts = dict(method=method, atol=1e-12, rtol=1e-10, initial_step=2)
            result = integrate_adaptive(field, 0, [1, 0], 1, **opts)
            self.assertTrue(result.rejected > 0 and result.accepted > 1)
            self.assertEqual(result.time, 1)
            self.assertLess(math.dist(result.state, [1+c-s, 1-s-c]), 1e-10)
            back = integrate_adaptive(field, 1, result.state, 0, **opts)
            self.assertEqual(back.time, 0)
            self.assertLess(math.dist(back.state, [1, 0]), 1e-10)
            self.assertRaises(ValueError, integrate_adaptive, field, 0, [1, 0], 1, max_steps=1, **opts)

    def test_reused_buffer(self):
        y, buffer = [0, 0], []

        def slope(t, point):
            point.clear()
            buffer[:] = [t*t, 1]
            return buffer

        for method in METHODS:
            r = integrate_adaptive(slope, 0, y, 1, method=method, initial_step=0.3)
            self.assertEqual(y, [0, 0])
            self.assertEqual((r.time, r.accepted), (1, 2))
            self.assertLess(math.dist(r.state, [1/3, 1]), 1e-14)

    def test_invalid(self):
        self.assertEqual(integrate_adaptive(self.fail, 0, [1], 0).accepted, 0)
        for opts in (dict(method="x"), dict(atol=0), dict(rtol=-1), dict(initial_step=0),
                     dict(initial_step=1e-30), dict(max_steps=True), dict(max_steps=0)):
            self.assertRaises(ValueError, integrate_adaptive, field, 1, [1, 0], 2, **opts)
        for method in METHODS:
            for bad in [[], [math.nan, 1], [0]]:
                self.assertRaises(ValueError, integrate_adaptive, lambda t, y: bad, 0, [1, 0], 1, method=method)
