"""Polynomial calculus, Newton interpolation, fixed-grid quadrature."""
from math import isfinite
from sys import float_info


def _finite(x):
    if type(x) not in (int, float):
        raise ValueError("Expected finite real numbers throughout")
    try:
        y = float(x)
    except OverflowError as exc:
        raise ValueError("Expected finite real numbers throughout") from exc
    if not isfinite(y):
        raise ValueError("Expected finite real numbers throughout")
    return y


def _vector(a):
    if not isinstance(a, (tuple, list)) or not a:
        raise ValueError("Expected a non-empty array")
    return [_finite(x) for x in a]


def polynomial_value(a, x):
    a, x = _vector(a), _finite(x)
    value = 0.0
    for c in reversed(a):
        value = _finite(x*value + c)
    return value


def polynomial_jet(a, x):
    a, x = _vector(a), _finite(x)
    value = first = second = 0.0
    for c in reversed(a):
        second = _finite(x*second + 2*first)
        first = _finite(x*first + value)
        value = _finite(x*value + c)
    return value, first, second


def derivative_coefficients(a):
    a = _vector(a)
    return [_finite(i*v) for i, v in enumerate(a) if i] or [0.0]


def antiderivative_coefficients(a):
    result = [0.0]
    for i, v in enumerate(_vector(a), 1):
        c = v/i
        # Under-resolved coefficient division can be amplified by evaluation.
        if i > 1 and v != 0 and abs(c) < float_info.min:
            raise ValueError("Primitive coefficient is under-resolved")
        result.append(c)
    return result


def polynomial_integral(a, lo, hi):
    a, lo, hi = _vector(a), _finite(lo), _finite(hi)
    if lo == hi:
        return 0.0
    width = _finite(hi-lo)
    p = q = 0.0
    coeff = antiderivative_coefficients(a)
    for i in range(len(coeff)-1, -1, -1):
        q = _finite(lo*q+p)
        if i > 0:
            p = _finite(hi*p+coeff[i])
    return _finite(width*q)


def _nodes(x):
    x = _vector(x)
    if len(x) > 512 or len(set(x)) != len(x):
        raise ValueError("Expected at most 512 distinct interpolation nodes")
    return x


def newton_coefficients(x, y):
    x, c = _nodes(x), _vector(y)
    if len(x) != len(c):
        raise ValueError("Expected one value per node")
    for order in range(1, len(x)):
        for i in range(len(x)-1, order-1, -1):
            span = _finite(x[i]-x[i-order])
            c[i] = _finite((c[i]-c[i-1])/span)
    return c


def evaluate_newton(x, c, t):
    x, c, t = _nodes(x), _vector(c), _finite(t)
    if len(x) != len(c):
        raise ValueError("Expected one coefficient per node")
    p = c[-1]
    for i in range(len(c)-2, -1, -1):
        p = _finite(p*_finite(t-x[i])+c[i])
    return p


def _quadrature(f, lo, hi, n, use_simpson):
    if not callable(f) or type(n) is not int or not 1 <= n <= 1_000_000 or (use_simpson and n % 2):
        raise ValueError("Expected a function and 1–1000000 panels (even for Simpson)")
    lo, hi = _finite(lo), _finite(hi)
    if lo == hi:
        return 0.0
    sign = 1 if lo < hi else -1
    if sign < 0:
        lo, hi = hi, lo
    width = _finite(hi-lo)
    h = width/n
    if h == 0:
        raise ValueError("Grid spacing is unresolved")
    total = correction = 0.0
    previous = lo
    for i in range(n+1):
        x = hi if i == n else _finite(lo+i*h)
        if i and not (previous < x <= hi and abs((x-previous)/h-1) <= 1e-8):
            raise ValueError("Grid spacing is unresolved or materially unequal")
        previous = x
        if use_simpson:
            w = (1 if i in (0, n) else 4 if i % 2 else 2)/(3*n)
        else:
            w = (0.5 if i in (0, n) else 1)/n
        value = _finite(f(x))
        weighted = _finite(w*value)
        if value != 0 and abs(weighted) < float_info.min:
            raise ValueError("Weighted quadrature term is under-resolved")
        term = _finite(weighted-correction)
        nxt = _finite(total+term)
        correction = _finite((nxt-total)-term)
        total = nxt
    return _finite(sign*(width*total))


def trapezoid(f, lo, hi, n):
    return _quadrature(f, lo, hi, n, False)


def simpson(f, lo, hi, n):
    return _quadrature(f, lo, hi, n, True)
