import math
import unittest

from python.elliptic import elliptic_e, elliptic_k, elliptic_k_from_complement


class EllipticTests(unittest.TestCase):
    def test_endpoints(self):
        self.assertEqual(elliptic_k(0), math.pi/2)
        self.assertEqual(elliptic_e(0), math.pi/2)
        self.assertEqual(elliptic_k_from_complement(0), math.inf)
        self.assertEqual(elliptic_k_from_complement(1), math.pi/2)
        for k in (-1, 1):
            self.assertEqual(elliptic_k(k), math.inf)
            self.assertEqual(elliptic_e(k), 1)

    def test_midpoint_quadrature(self):
        n = 1024
        h = math.pi / (2*n)
        for k in (0.125, 0.5, 0.9, 0.99, 0.999):
            roots = [math.sqrt(1 - (k*math.sin((i + 0.5)*h))**2) for i in range(n)]
            first, second = h*sum(1/r for r in roots), h*sum(roots)
            for x in (k, -k):
                self.assertAlmostEqual(elliptic_k(x), first, delta=1e-14*first)
                self.assertAlmostEqual(elliptic_e(x), second, delta=1e-14*second)
            self.assertAlmostEqual(elliptic_k_from_complement(math.sqrt(1-k*k)), first, delta=1e-14*first)

    def test_singularity(self):
        # DLMF §19.12 to first order in r = k′².
        for d in (2**-30, 2**-40, 2**-53):
            r = 2*d - d*d
            z = math.log(4 / math.sqrt(r))
            self.assertAlmostEqual(elliptic_k(1-d), z + r*(z-1)/4, delta=3e-15*z)
            self.assertAlmostEqual(elliptic_e(1-d), 1 + r*(z-0.5)/2, delta=3e-15)
        for q in (1e-12, 1e-120, 1e-300, math.ulp(0.0)):
            z = math.log(4) - math.log(q)
            self.assertAlmostEqual(elliptic_k_from_complement(q), z, delta=2e-15*z)

    def test_invalid(self):
        for f in (elliptic_k, elliptic_e, elliptic_k_from_complement):
            for x in (math.nextafter(1, 2), -2, math.nan, -math.inf, math.inf, "1", True, None):
                self.assertRaises(ValueError, f, x)
        self.assertRaises(ValueError, elliptic_k_from_complement, -math.ulp(0.0))
