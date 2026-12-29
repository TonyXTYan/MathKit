"""Small dense systems, centred differences and implicit vector steps. See docs/implicit.md."""
from math import isfinite, sqrt
from sys import float_info
from typing import NamedTuple


class NewtonResult(NamedTuple):
    root: list[float]
    residual: float
    iterations: int


def _finite(x):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError("Expected finite numbers throughout")
    return float(x)


def _vector(x, n=None):
    if not isinstance(x, (list, tuple)) or not x or (n is not None and len(x) != n):
        raise ValueError("Expected a non-empty vector of the required length")
    return [_finite(v) for v in x]


def _norm(x):
    return max(map(abs, x))


def solve_linear(matrix, rhs):
    """Solve A x = b by row scaling and partial pivoting."""
    x = _vector(rhs)
    n = len(x)
    if not isinstance(matrix, (list, tuple)) or len(matrix) != n:
        raise ValueError("Expected a square matrix")
    a = []
    for row, b in zip(matrix, x):
        values = _vector(row, n)
        scale = _norm(values)
        if not scale:
            raise ValueError("Singular system")
        a.append([v/scale for v in values] + [_finite(b/scale)])
    for k in range(n):
        pivot = max(range(k, n), key=lambda i: abs(a[i][k]))
        a[k], a[pivot] = a[pivot], a[k]
        if abs(a[k][k]) <= n*float_info.epsilon:
            raise ValueError("Numerically singular system")
        for i in range(k+1, n):
            factor = a[i][k]/a[k][k]
            for j in range(k+1, n+1):
                a[i][j] = _finite(a[i][j] - factor*a[k][j])
    for i in reversed(range(n)):
        x[i] = _finite((a[i][n] - sum(a[i][j]*x[j] for j in range(i+1, n))) / a[i][i])
    return x


def _offset(x, i, delta):
    result = x.copy()
    result[i] = _finite(x[i]+delta)
    return result


def _width(x, power):
    return float_info.epsilon**power * max(1.0, abs(x))


def jacobian(f, point):
    """Rows are output components and columns are input coordinates."""
    x = _vector(point)
    return _derivatives(f, x, len(_vector(f(x.copy()))))


def _derivatives(f, x, count):
    rows = [[] for _ in range(count)]
    for j, v in enumerate(x):
        h = _width(v, 1/3)
        span = (v+h) - (v-h)
        a = _vector(f(_offset(x, j, h)), len(rows))
        b = _vector(f(_offset(x, j, -h)), len(rows))
        for row, p, q in zip(rows, a, b):
            row.append(_finite((p-q)/span))
    return rows


def gradient(f, point):
    return jacobian(lambda p: [f(p)], point)[0]


def hessian(f, point):
    """Three-point diagonal and four-corner mixed second differences."""
    x = _vector(point)
    value = lambda p: _finite(f(p.copy()))
    centre = value(x)
    H = [[0.0]*len(x) for _ in x]
    for i, v in enumerate(x):
        h = _width(v, 1/4)
        a, b = _offset(x, i, h), _offset(x, i, -h)
        span = a[i] - b[i]
        H[i][i] = _finite(2*((value(a)-centre)/(a[i]-v) - (centre-value(b))/(v-b[i]))/span)
        for j in range(i):
            d = _width(x[j], 1/4)

            def slope(p):
                return (value(_offset(p, j, d)) - value(_offset(p, j, -d))) / ((x[j]+d)-(x[j]-d))

            H[i][j] = H[j][i] = _finite((slope(a)-slope(b))/span)
    return H


def newton_solve(f, initial, *, tolerance=1e-12, max_iterations=32):
    """Solve F(x) = 0 with a bound on the infinity norm of F."""
    if _finite(tolerance) <= 0 or type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("Expected positive tolerance and iteration limit")
    return _newton(f, _vector(initial), tolerance, max_iterations, False)


def _newton(f, initial, tolerance, max_iterations, relative):
    root = initial

    def evaluate(x):
        return _vector(f(x.copy()), len(initial))

    r = evaluate(root)
    for iterations in range(max_iterations+1):
        residual = _norm(r)
        unit = max(_norm(initial), _norm(root)) if relative else 1
        if residual <= tolerance*unit:
            return NewtonResult(root, residual, iterations)
        if iterations == max_iterations:
            break
        delta = solve_linear(_derivatives(evaluate, root, len(r)), r)
        for j in range(25):
            trial = [_finite(x - 2.0**-j * d) for x, d in zip(root, delta)]
            new = evaluate(trial)
            if _norm(new) < residual:
                root, r = trial, new
                break
        else:
            raise ValueError("Newton residual failed to decrease")
    raise ValueError("Newton iteration limit exceeded")


# Stage times, stage weights and optional output weights. Eliminate known stages.
_d = sqrt(3)/6
_BE = ([1], [[1]], None)
_MID = ([1/2], [[1/2]], [1])
_TRAP = ([1], [[1/2]], None)
_GL = ([1/2-_d, 1/2+_d], [[1/4, 1/4-_d], [1/4+_d, 1/4]], [1/2, 1/2])
_RADAU = ([1/3, 1], [[5/12, -1/12], [3/4, 1/4]], None)
_BDF = ([1], [[2/3]], None)


def _implicit(table, f, t, state, h, previous=None):
    if not callable(f):
        raise TypeError("Expected a derivative function")
    t, y, h = _finite(t), _vector(state), _finite(h)
    n = len(y)
    old = _vector(previous, n) if table is _BDF else None
    if h == 0:
        return y
    end = _finite(t+h)
    if end == t:
        raise ValueError("Step cannot advance time")
    c, rows, weights = table
    times = [end if v == 1 else _finite(t + v*h) for v in c]
    if any(s in (t, end) and v != 1 for s, v in zip(times, c)):
        raise ValueError("Step cannot resolve an interior stage")
    base = y
    if old:
        base = [_finite(v + (v-u)/3) for v, u in zip(y, old)]
    if table is _TRAP:
        base = [_finite(v + h/2*u) for v, u in zip(y, _vector(f(t, y.copy()), n))]

    def rates(z):
        return [_vector(f(s, z[j*n:(j+1)*n]), n) for j, s in enumerate(times)]

    def change(row, k, i):
        return h*sum(w*v[i] for w, v in zip(row, k))

    def residual(z):
        k = rates(z)
        return [z[j*n+i] - v - change(row, k, i)
                for j, row in enumerate(rows) for i, v in enumerate(base)]

    root = _newton(residual, y*len(times), 1e-12, 32, True).root
    if weights is None:
        return root[-n:]
    k = rates(root)
    return [_finite(v + change(weights, k, i)) for i, v in enumerate(y)]


def backward_euler_step(f, t, y, h):
    return _implicit(_BE, f, t, y, h)


def implicit_midpoint_step(f, t, y, h):
    return _implicit(_MID, f, t, y, h)


def trapezoidal_step(f, t, y, h):
    return _implicit(_TRAP, f, t, y, h)


def gauss_legendre4_step(f, t, y, h):
    return _implicit(_GL, f, t, y, h)


def radau_iia3_step(f, t, y, h):
    return _implicit(_RADAU, f, t, y, h)


def bdf2_step(f, t, y, h, previous):
    return _implicit(_BDF, f, t, y, h, previous)
