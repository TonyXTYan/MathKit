"""Exact map derivatives, finite-time growth and sampled orbit checks in SymPy."""
from typing import NamedTuple

from sympy import Matrix, Rational, log, simplify, sqrt, symbols, sympify


def _column(x, n=None):
    v = Matrix(x)
    if v.cols != 1 or not v.rows or (n is not None and v.rows != n):
        raise ValueError("Expected a non-empty column of the specified length")
    return v


def _count(n, lo=1):
    if type(n) is not int or n < lo:
        raise ValueError("Invalid count")
    return n


def tangent_map(mapping, coordinates):
    """Return the exact action of a differentiable map's Jacobian on a direction."""
    q = _column(coordinates)
    jac = _column(mapping(q), len(q)).jacobian(q)
    return lambda x, u: jac.subs(dict(zip(q, _column(x, len(q)))), simultaneous=True)*_column(u, len(q))


class Growth(NamedTuple):
    state: Matrix
    direction: Matrix
    exponent: object


def lyapunov(mapping, tangent, x, u, steps, dt=1, burn=0):
    """Assume real states, positive sample time and a nonzero tangent at every step."""
    _count(steps)
    _count(burn, 0)
    x = _column(x)
    if sympify(dt, strict=True).is_nonpositive:
        raise ValueError("Expected a positive interval")

    def length(z):
        size = sqrt(z.dot(z))
        if size.is_zero:
            raise ValueError("Collapsed tangent")
        return size

    u = _column(u, len(x))
    u = u/length(u)
    growth = 0
    for i in range(steps+burn):
        z = _column(tangent(x, u), len(x))
        size = length(z)
        u, x = z/size, _column(mapping(x), len(x))
        if i >= burn:
            growth += log(size)
    return Growth(x, u, simplify(growth/(steps*dt)))


def bifurcation_sweep(mapping, parameters, x0, burn, keep):
    _count(burn, 0)
    _count(keep)
    rows = []
    for p in parameters:
        x, row = sympify(x0), []
        for i in range(burn+keep):
            x = mapping(sympify(p), x)
            if i >= burn:
                row.append(x)
        rows.append(row)
    return rows


def detect_period(values, max_period, tolerance=0):
    if tolerance < 0 or not values:
        raise ValueError("Need samples and non-negative tolerance")
    for lag in range(1, min(_count(max_period), len(values)//3)+1):
        if all(abs(values[i]-values[i-lag]) <= tolerance for i in range(-2*lag, 0)):
            return lag
    return 0


def poincare_section(points, axis, level, direction=1):
    a = Matrix(points)
    if a.rows < 2 or not 0 <= axis < a.cols or direction not in (-1, 0, 1):
        raise ValueError("Invalid section")
    hits = []
    for i in range(1, a.rows):
        x, y = a[i-1, axis], a[i, axis]
        if (x < level <= y and direction >= 0) or (y <= level < x and direction <= 0):
            s = (level-x)/(y-x)
            hits.append(((1-s)*a[i-1, :] + s*a[i, :]).T)
    return hits


def recurrence_stats(points, small, large, skip=0):
    a = Matrix(points)
    if not 0 < small < large or not a.cols or _count(skip, 0) >= a.rows-1:
        raise ValueError("Invalid series, radii or exclusion window")
    pairs = inner = outer = 0
    for i in range(a.rows):
        for j in range(i+1+skip, a.rows):
            d = a[i, :] - a[j, :]
            d2 = d.dot(d)
            pairs += 1
            if d2 <= small**2:
                inner += 1
            if d2 <= large**2:
                outer += 1
    return pairs, inner, outer, log(Rational(outer, inner))/log(sympify(large)/small) if inner else None


if __name__ == "__main__":
    x = symbols("x", real=True)
    mapping = lambda z: [z[0]**2]
    tangent = tangent_map(mapping, [x])
    assert tangent([3], [2]) == Matrix([12])
    result = lyapunov(mapping, tangent, [2], [1], 2, 1, 1)
    assert result.state == Matrix([256]) and simplify(result.exponent-log(16)) == 0
    rows = bifurcation_sweep(lambda p, z: p*z, [1, -1], 2, 3, 6)
    assert [detect_period(row, 3) for row in rows] == [1, 2]
    assert poincare_section([[-1, 0], [2, 1]], 0, 0) == [Matrix([0, Rational(1, 3)])]
    assert recurrence_stats([[0], [1], [2], [3]], 1, 2) == (6, 3, 5, log(Rational(5, 3))/log(2))
    print("Exact tangent growth, period, crossing and pair counts checked")
