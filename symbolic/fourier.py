"""Exact and symbolic planar signals, with time in cycles and phase in radians."""

from sympy import Rational, cos, pi, sin, sqrt, symbols, sympify, trigsimp


def _real(x):
    value = sympify(x, strict=True)
    if value.is_real is not True:
        raise ValueError("Expected a real expression")
    return value


def _frequency(k):
    k = sympify(k, strict=True)
    if not k.is_Integer or abs(k) >= 2**53:
        raise ValueError("Expected an integer frequency of magnitude below 2^53")
    return k


def lissajous(t, p, q, phase=0):
    """Evaluate the two oscillators at t cycles."""
    t = _real(t)
    return sin(2*pi*_frequency(p)*t + _real(phase)), sin(2*pi*_frequency(q)*t)


def _rotate(x, y, a):
    return x*cos(a) - y*sin(a), y*cos(a) + x*sin(a)


def fourier_coefficients(samples):
    """Direct normalised complex DFT, with positive Nyquist frequency."""
    points = [(_real(x), _real(y)) for x, y in samples]
    n = len(points)
    if not n:
        raise ValueError("Expected at least one sample")
    terms = []
    for index in range(n):
        k = index if index <= n//2 else index - n
        x, y = 0, 0
        for j, (u, v) in enumerate(points):
            a, b = _rotate(u, v, -2*pi*k*j/n)
            x, y = x+a, y+b
        terms.append((k, x/n, y/n))
    return terms


def fourier_point(terms, t):
    """Sum the supplied rotating vectors at t cycles."""
    t = _real(t)
    x, y = 0, 0
    for k, u, v in terms:
        a, b = _rotate(_real(u), _real(v), 2*pi*_frequency(k)*t)
        x, y = x+a, y+b
    return x, y


if __name__ == "__main__":
    t = symbols("t", real=True)
    circle = fourier_coefficients([(1, 0), (0, -1), (-1, 0), (0, 1)])
    assert circle == [(0, 0, 0), (1, 0, 0), (2, 0, 0), (-1, 1, 0)]
    assert fourier_point(circle[-1:], Rational(1, 8)) == (sqrt(2)/2, -sqrt(2)/2)
    assert fourier_point(circle, t) == lissajous(t, 1, -1, pi/2)
    assert fourier_point(fourier_coefficients([(1, 0), (-1, 0)]), Rational(1, 4)) == (0, 1)

    # Invert an arbitrary planar signal at each sample, in exact arithmetic.
    for n in (1, 3, 4):
        points = [(symbols(f"x{j}", real=True), symbols(f"y{j}", real=True)) for j in range(n)]
        spectrum = fourier_coefficients(points)
        for j, (x, y) in enumerate(points):
            u, v = fourier_point(spectrum, Rational(j, n))
            assert trigsimp((x-u).expand()) == trigsimp((y-v).expand()) == 0
    print("Exact Fourier orientation, Nyquist and inversion checks passed")
