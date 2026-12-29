"""Finite-data diagnostics for sampled maps and flows. See docs/diagnostics.md."""
from math import dist, hypot, isfinite, log
from typing import NamedTuple, Optional


def _finite(x):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError("Expected a finite number")
    return float(x)


def _count(n, minimum=1):
    if type(n) is not int or n < minimum:
        raise ValueError("Invalid count or index")
    return n


def _vector(x, n=None):
    if not isinstance(x, (tuple, list)) or not x or (n is not None and len(x) != n):
        raise ValueError("Expected a non-empty vector of the specified length")
    return list(map(_finite, x))


def _trajectory(points):
    if len(points) < 2:
        raise ValueError("Need at least two samples")
    return [_vector(v, len(points[0])) for v in points]


class Growth(NamedTuple):
    state: list[float]
    direction: list[float]
    exponent: float


def lyapunov(mapping, tangent, x, u, steps, dt=1, burn=0):
    """Finite-time growth from tangent(x, u) = Dmapping(x) u, scaled by time."""
    _count(steps)
    _count(burn, 0)
    if _finite(dt) <= 0:
        raise ValueError("Expected positive time per step")
    x = _vector(x)

    def unit(z):
        length = _finite(hypot(*z))
        if not length:
            raise ValueError("Tangent direction collapsed")
        return [v/length for v in z], log(length)

    u, _ = unit(_vector(u, len(x)))
    growth = 0.0
    for i in range(steps + burn):
        u, g = unit(_vector(tangent(x[:], u[:]), len(x)))
        x = _vector(mapping(x[:]), len(x))
        if i >= burn:
            growth += g
    return Growth(x, u, _finite(growth/steps/dt))


def bifurcation_sweep(mapping, parameters, x0, burn, keep):
    _count(keep)
    _count(burn, 0)
    rows = []
    for p in _vector(parameters):
        x = _finite(x0)
        row = []
        for i in range(burn + keep):
            x = _finite(mapping(p, x))
            if i >= burn:
                row.append(x)
        rows.append(row)
    return rows


def detect_period(values, max_period, tolerance):
    x = _vector(values)
    if _finite(tolerance) < 0:
        raise ValueError("Expected a non-negative tolerance")
    for lag in range(1, min(_count(max_period), len(x)//3) + 1):
        if all(abs(x[i]-x[i-lag]) <= tolerance for i in range(-2*lag, 0)):
            return lag
    return 0


def poincare_section(points, axis, level, direction=1):
    """Linear crossings, excluding each segment's start and including its end."""
    path = _trajectory(points)
    level = _finite(level)
    if _count(axis, 0) >= len(path[0]) or type(direction) is not int or direction not in (-1, 0, 1):
        raise ValueError("Invalid section axis or direction")
    hits = []
    for a, b in zip(path, path[1:]):
        if (a[axis] < level <= b[axis] and direction >= 0) or (b[axis] <= level < a[axis] and direction <= 0):
            s = (level-a[axis])/_finite(b[axis]-a[axis])
            row = [_finite((1-s)*x+s*y) for x, y in zip(a, b)]
            row[axis] = level
            hits.append(row)
    return hits


class Recurrence(NamedTuple):
    pairs: int
    inner: int
    outer: int
    dimension: Optional[float]


def recurrence_stats(points, small, large, skip=0):
    path = _trajectory(points)
    if not 0 < _finite(small) < _finite(large) or _count(skip, 0) >= len(path)-1:
        raise ValueError("Expected ordered positive radii and at least one eligible pair")
    width = log(large)-log(small)
    if not width:
        raise ValueError("Indistinguishable log radii")
    pairs = inner = outer = 0
    for i, a in enumerate(path):
        for j in range(i+skip+1, len(path)):
            d = _finite(dist(a, path[j]))
            pairs += 1
            inner += d <= small
            outer += d <= large
    return Recurrence(pairs, inner, outer, log(outer/inner)/width if inner else None)
