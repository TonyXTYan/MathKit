import unittest
from fractions import Fraction
from math import cos, dist, inf, nan, pi, sin, sqrt

from python.fourier import fourier_coefficients, fourier_point, lissajous


class FourierTests(unittest.TestCase):
    def test_orientation_and_nyquist(self):
        terms = fourier_coefficients([(1, 0), (0, -1), (-1, 0), (0, 1)])
        self.assertEqual([k for k, x, y in terms], [0, 1, 2, -1])
        for k, x, y in terms:
            self.assertLess(dist((x, y), (1 if k == -1 else 0, 0)), 1e-13)
        self.assertLess(dist(fourier_point(terms[-1:], 1/8), (sqrt(0.5), -sqrt(0.5))), 1e-13)
        # The two possible signs agree at the samples and disagree halfway between.
        nyquist = fourier_coefficients([(1, 0), (-1, 0)])
        self.assertLess(dist(fourier_point(nyquist, 1/4), (0, 1)), 1e-13)
        self.assertEqual(fourier_point([], -0.5), (0, 0))

    def test_reconstruction_and_parseval(self):
        for n in (1, 7, 12):
            points = [(j/n, cos(j)) for j in range(n)]
            terms = fourier_coefficients(points)
            self.assertAlmostEqual(sum(x*x+y*y for k, x, y in terms),
                                   sum(x*x+y*y for x, y in points)/n, delta=1e-13)
            for j, sample in enumerate(points):
                self.assertLess(dist(fourier_point(terms, j/n), sample), 1e-13)

    def test_lissajous_between_samples(self):
        self.assertLess(dist(lissajous(-0.25, 1, -1), (-1, 1)), 1e-13)
        self.assertLess(dist(lissajous(0, 1, 1, pi/2), (1, 0)), 1e-13)
        terms = fourier_coefficients([lissajous(j/16, 3, 2, 0.4) for j in range(16)])
        dominant = [(k, x, y) for k, x, y in terms if x*x+y*y > 1e-20]
        self.assertEqual([k for k, x, y in dominant], [2, 3, -3, -2])
        self.assertLess(dist(fourier_point(dominant, 0.37), lissajous(0.37, 3, 2, 0.4)), 1e-13)

    def test_large_frequencies_keep_their_phase(self):
        for k in (2**53 - 1, 1 - 2**53, 2**40 + 1):
            for t in (0.75, 0.1 + 0.2, -0.625, 0.5 + 2**-52):
                a = 2*pi*float(k*Fraction(t) % 1)
                self.assertLess(dist(fourier_point([(k, 1, 0)], t), (cos(a), sin(a))), 1e-13)

    def test_invalid(self):
        for samples in ([], [(nan, 0)], [(1,)], [(1e308, 0), (1e308, 0)]):
            self.assertRaises(ValueError, fourier_coefficients, samples)
        for k in (0.5, 2**53, inf, True):
            self.assertRaises(ValueError, lissajous, 0, k, 1)
            self.assertRaises(ValueError, fourier_point, [(k, 1, 0)], 0)
        self.assertRaises(ValueError, fourier_point, [], inf)
        self.assertRaises(ValueError, fourier_point, [(1, 0, nan)], 0)
