import math
import unittest

from python.ode import midpoint_step, rk4_step


def oscillator(t, y):
    return [y[1], t - y[0]]


def error(step, n):
    y = [1, 0]
    for i in range(n):
        y = step(oscillator, i / n, y, 1 / n)
    # x″ + x = t, with x(0) = 1 and x′(0) = 0.
    s, c = math.sin(1), math.cos(1)
    return math.hypot(y[0] - (1 + c - s), y[1] - (1 - s - c))


class StepTests(unittest.TestCase):
    def test_forced_oscillator(self):
        for step, order, reference, bound in [
            (midpoint_step, 2, [0.995, -0.095], 6e-4),
            (rk4_step, 4, [0.9951708333333333, -0.0948375], 8e-8),
        ]:
            with self.subTest(order=order):
                y = step(oscillator, 0, [1, 0], 0.1)
                self.assertLess(math.dist(y, reference), 1e-15)
                fine = error(step, 20)
                self.assertLess(fine, bound)
                self.assertLess(abs(error(step, 10) / fine / 2**order - 1), 0.01)

    def test_backwards(self):
        for step, bound in [(midpoint_step, 3e-4), (rk4_step, 2e-8)]:
            y = [1]
            for i in range(20):
                y = step(lambda t, p: [p[0]**2], -i / 20, y, -1 / 20)
            self.assertLess(abs(y[0] - 0.5), bound)  # y(t) = 1/(1−t)

    def test_copies(self):
        y, buffer = [1, 0], []

        def derivative(t, point):
            buffer[:] = oscillator(t, point)
            point.clear()
            return buffer

        for step in (midpoint_step, rk4_step):
            self.assertEqual(step(derivative, 0, y, 0.1), step(oscillator, 0, y, 0.1))
            self.assertEqual(y, [1, 0])
            self.assertEqual(step(self.fail, 0, y, 0), y)

    def test_invalid(self):
        for step in (midpoint_step, rk4_step):
            for bad in ([], [math.nan], [True], ["1"], None):
                self.assertRaises(ValueError, step, oscillator, 0, bad, 1)
                self.assertRaises(ValueError, step, lambda t, p: bad, 0, [1], 1)
            self.assertRaises(ValueError, step, lambda t, p: [0, 0], 0, [1], 1)
            self.assertRaises(ValueError, step, lambda t, p: [math.inf if t else 1], 0, [1], 1)
            self.assertRaises(ValueError, step, lambda t, p: [1e308], 0, [1], 4)
            self.assertRaises(ValueError, step, oscillator, 0, [1, 0], math.nan)
            self.assertRaises(ValueError, step, oscillator, math.inf, [1, 0], 1)
            self.assertRaises(ValueError, step, oscillator, 1e20, [1, 0], 1)
            self.assertRaises(TypeError, step, None, 0, [1], 1)


if __name__ == "__main__":
    unittest.main()
