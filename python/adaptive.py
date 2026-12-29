"""Explicit vector methods for y′ = f(t, y). See docs/adaptive.md."""
from math import copysign, isfinite
from typing import NamedTuple

# Stage times, strict lower triangle, advancing weights, lower-order weights.
EULER = ([0], [[]],
    [1], [])

HEUN = ([0, 1], [[], [1]],
    [1/2, 1/2], [])

RALSTON = ([0, 2/3], [[], [2/3]],
    [1/4, 3/4], [])

DOPRI5 = ([0, 1/5, 3/10, 4/5, 8/9, 1, 1], [
        [],
        [1/5],
        [3/40, 9/40],
        [44/45, -56/15, 32/9],
        [19372/6561, -25360/2187, 64448/6561, -212/729],
        [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656],
        [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84]
    ],
    [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0],
    [5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40])

RKF45 = ([0, 1/4, 3/8, 12/13, 1, 1/2], [
        [],
        [1/4],
        [3/32, 9/32],
        [1932/2197, -7200/2197, 7296/2197],
        [439/216, -8, 3680/513, -845/4104],
        [-8/27, 2, -3544/2565, 1859/4104, -11/40]
    ],
    [16/135, 0, 6656/12825, 28561/56430, -9/50, 2/55],
    [25/216, 0, 1408/2565, 2197/4104, -1/5, 0])


class Solution(NamedTuple):
    time: float
    state: list[float]
    accepted: int
    rejected: int


def _finite(x):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError("Expected finite numbers throughout the step")
    return float(x)


def _vector(values, n=None):
    if not isinstance(values, (list, tuple)) or not values or (n is not None and len(values) != n):
        raise ValueError("Expected a non-empty vector matching the state")
    return [_finite(x) for x in values]


def _time(t, h, end, c):
    if c == 0:
        return t
    if c == 1:
        return end
    s = _finite(t + c*h)
    if s == t or s == end:
        raise ValueError("Step cannot resolve an interior stage")
    return s


def _rk(f, t, y, h, end, table):
    times, rows, high, low = table
    slopes = []

    def increment(row):
        return [_finite(h*sum(a*k[i] for a, k in zip(row, slopes))) for i in range(len(y))]

    def shifted(row):
        return [_finite(x+v) for x, v in zip(y, increment(row))]

    for c, row in zip(times, rows):
        slopes.append(_vector(f(_time(t, h, end, c), shifted(row)), len(y)))
    error = increment([a-b for a, b in zip(high, low)]) if low else []
    return shifted(high), error


def _fixed(f, t, y, h, table):
    t, y, h = _finite(t), _vector(y), _finite(h)
    if not callable(f):
        raise TypeError("Expected a derivative function")
    if h == 0:
        return y
    end = _finite(t+h)
    if end == t:
        raise ValueError("Step cannot advance time")
    return _rk(f, t, y, h, end, table)[0]


def euler_step(f, t, y, h):
    return _fixed(f, t, y, h, EULER)


def heun_step(f, t, y, h):
    return _fixed(f, t, y, h, HEUN)


def ralston_step(f, t, y, h):
    return _fixed(f, t, y, h, RALSTON)


def _extrapolate(f, t, y, h, end):
    # Fixed-depth Bulirsch–Stoer on increments to retain small differences.
    first = _vector(f(t, y.copy()), len(y))

    def shifted(z):
        return [_finite(x+v) for x, v in zip(y, z)]

    def midpoint(n):
        d = h/n
        left, right = [0.0]*len(y), [d*v for v in first]
        for j in range(1, n):
            slope = _vector(f(_time(t, h, end, j/n), shifted(right)), len(y))
            left, right = right, [x + 2*d*v for x, v in zip(left, slope)]
        last = _vector(f(end, shifted(right)), len(y))
        return [x/2 + z/2 + d*v/2 for x, z, v in zip(left, right, last)]

    a, b, c = map(midpoint, (2, 4, 6))
    low = [z + (z-x)*4/5 for x, z in zip(b, c)]
    error = [_finite((v - (z + (z-x)/3))/8) for v, z, x in zip(low, b, a)]
    return shifted([v+e for v, e in zip(low, error)]), error


def integrate_adaptive(f, t, y, target, *, method="dopri5", initial_step=None,
                       atol=1e-9, rtol=1e-6, max_steps=10000):
    """Integrate to target in either direction. initial_step is a positive magnitude."""
    if not callable(f):
        raise TypeError("Expected a derivative function")
    t, y, target = _finite(t), _vector(y), _finite(target)
    span = _finite(target-t)
    size = abs(span) if initial_step is None else _finite(initial_step)
    atol, rtol = _finite(atol), _finite(rtol)
    if (method not in ("dopri5", "rkf45", "bs") or atol <= 0 or rtol < 0 or
            type(max_steps) is not int or max_steps < 1 or (initial_step is not None and size <= 0)):
        raise ValueError("Invalid method, tolerances or step limits")
    accepted = rejected = 0
    while t != target:
        if accepted + rejected >= max_steps:
            raise ValueError("Step attempt limit exceeded")
        remaining = target - t
        h = copysign(min(size, abs(remaining)), span)
        end = target if h == remaining else t+h
        if end == t:
            raise ValueError("Step cannot advance time")
        if method == "bs":
            new, error = _extrapolate(f, t, y, h, end)
        else:
            new, error = _rk(f, t, y, h, end, DOPRI5 if method == "dopri5" else RKF45)
        norm = max(abs(e)/_finite(atol + rtol*max(abs(x), abs(z))) for e, x, z in zip(error, y, new))
        if norm <= 1:
            t, y = end, new
            accepted += 1
        else:
            rejected += 1
        factor = 5 if norm == 0 else min(5, max(0.2, 0.9*norm**-0.2))
        size = abs(h)*factor
    return Solution(target, y, accepted, rejected)
