"""Periodic planar signals. Points are (x, y), terms are (k, x, y). See docs/oscillations.md."""

from cmath import rect
from math import fmod, isfinite, sin, tau


def _finite(x):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError("Expected a finite real number")
    return float(x)


def _halves(x):
    c = 134217729 * x  # 2^27 + 1
    high = c - (c - x)
    return high, x - high


def _angle(k, t):
    # A large k t is rounded before its whole turns come off, so add back the rounding error
    # of the product, found by Dekker's method.
    if type(k) not in (int, float) or not abs(k) < 2**53 or int(k) != k:
        raise ValueError("Expected an integer frequency of magnitude below 2^53")
    k, f = float(k), fmod(t, 1)
    product = k * f
    (a, b), (c, d) = _halves(k), _halves(f)
    error = b * d - (((product - a * c) - b * c) - a * d)
    return tau * (fmod(product, 1) + error)


def _point(z):
    return _finite(z.real), _finite(z.imag)


def lissajous(t, p, q, phase=0):
    """Evaluate the two oscillators at t cycles, with phase in radians."""
    t = _finite(t)
    return sin(_angle(p, t) + _finite(phase)), sin(_angle(q, t))


def fourier_coefficients(samples):
    """Direct normalised complex DFT, with positive Nyquist frequency."""
    points = [complex(_finite(x), _finite(y)) for x, y in samples]
    n = len(points)
    if not n:
        raise ValueError("Expected at least one sample")
    terms = []
    for index in range(n):
        k = index if index <= n // 2 else index - n
        z = sum(p * rect(1, -tau * ((k*j) % n) / n) for j, p in enumerate(points))
        terms.append((k, *_point(z / n)))
    return terms


def fourier_point(terms, t):
    """Sum the supplied rotating vectors at t cycles."""
    t = _finite(t)
    z = 0j
    for k, x, y in terms:
        z += complex(_finite(x), _finite(y)) * rect(1, _angle(k, t))
    return _point(z)
