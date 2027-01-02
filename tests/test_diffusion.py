import unittest
from itertools import product
from math import cos, inf, pi

from python.diffusion import diffusion_gain, periodic_diffusion


class DiffusionTests(unittest.TestCase):
    def test_rectangular_spectrum(self):
        for sizes in [(2,), (7,), (6, 7), (5, 4, 3), (2, 3, 4, 5)]:
            h = [0.5 + i / 3 for i in range(len(sizes))]
            grid = periodic_diffusion(sizes, h, 1.3)
            maximum = 0
            for k in product(*(range(n) for n in sizes)):
                rate = sum(1.3 * (2 - 2*cos(2*pi*j/n)) / a**2 for j, n, a in zip(k, sizes, h))
                maximum = max(maximum, rate)
                self.assertAlmostEqual(rate, grid.rate(k), delta=3e-14)
                self.assertLessEqual(abs(diffusion_gain(grid.rate(k), grid.max_step)), 1 + 1e-15)
            self.assertAlmostEqual(maximum, grid.max_rate, delta=3e-14)
            self.assertLess(diffusion_gain(maximum, 1.00001 * grid.max_step), -1)

    def test_edge_and_reflection(self):
        grid = periodic_diffusion([8, 6], [1, 1], 1)
        self.assertEqual(grid.fastest, (4, 3))
        self.assertEqual(grid.max_step, 0.25)
        self.assertEqual(diffusion_gain(grid.rate((0, 0)), grid.max_step), 1)
        self.assertEqual(diffusion_gain(grid.rate(grid.fastest), grid.max_step), -1)
        n = 2**53 - 1
        huge = periodic_diffusion([n], [1], 1)
        self.assertEqual(huge.rate([n-1]), huge.rate([1]))

    def test_extreme_scales(self):
        # For three cells the largest sine squared is 3/4, even when 4D overflows.
        odd = periodic_diffusion([3], [1], 5e307)
        self.assertAlmostEqual(odd.max_rate / 1.5e308, 1, delta=2e-15)
        self.assertEqual(odd.rate([1]), odd.rate([2]))
        self.assertAlmostEqual(diffusion_gain(odd.max_rate, odd.max_step), -1, delta=2e-15)
        for scale in (1e-200, 1e200):
            even = periodic_diffusion([2], [scale], scale)
            self.assertAlmostEqual(even.max_step / (scale / 2), 1, delta=2e-15)

    def test_invalid(self):
        for args in [([], [], 1), ([2], [1], 0), ([3], [], 1), ([2**53], [1], 1),
                     ([1], [1], 1), ([3], [0], 1), ([3], [1e-300], 1), ([3], [1], True)]:
            self.assertRaises(ValueError, periodic_diffusion, *args)
        grid = periodic_diffusion([4], [1], 1)
        for k in [[], [4], [-1], [1.5], [True]]:
            self.assertRaises(ValueError, grid.rate, k)
        for step in [inf, -1, 1e308, '1']:
            self.assertRaises(ValueError, diffusion_gain, 4, step)
