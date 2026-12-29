"""Fixed-grid solver comparisons and stability probes. See docs/benchmark.md."""
from math import dist, hypot, isfinite, log
from time import perf_counter
from typing import NamedTuple, Optional


def _finite(x):
    if type(x) not in (float, int) or not isfinite(x):
        raise ValueError("Expected a finite number")
    return float(x)


def _vector(x, n=None):
    if not isinstance(x, (tuple, list)) or not x or (n is not None and len(x) != n):
        raise ValueError("Expected a non-empty vector of the specified length")
    return list(map(_finite, x))


class Response(NamedTuple):
    real: float
    imag: float
    gain: float


def stability_response(step, re, im=0):
    """One unit step for y′ = (re + i im)y starting at 1."""
    re, im = _finite(re), _finite(im)

    def f(t, y):
        return [re*y[0]-im*y[1], im*y[0]+re*y[1]]

    x, y = _vector(step(f, 0.0, [1.0, 0.0], 1.0), 2)
    return Response(x, y, _finite(hypot(x, y)))


def convergence_order(coarse, fine, ratio=2):
    if min(_finite(coarse), _finite(fine)) <= 0 or _finite(ratio) <= 1:
        raise ValueError("Expected positive errors and a refinement ratio above one")
    return (log(coarse)-log(fine))/log(ratio)


def symplectic_defect(matrix):
    """Frobenius norm of MᵀJM − J with grouped (q,p) ordering."""
    n = len(matrix)
    if not n or n % 2:
        raise ValueError("Expected a matrix of even order")
    a = [_vector(row, n) for row in matrix]
    d, error = n//2, 0.0
    for i in range(n):
        for j in range(i+1, n):
            value = sum(a[k][i]*a[d+k][j] - a[d+k][i]*a[k][j] for k in range(d))
            error = hypot(error, value - (j == i+d))
    return _finite(2**0.5 * error)


class Report(NamedTuple):
    state: list[float]
    error: float
    relative_error: Optional[float]
    peak_drift: list[float]
    evaluations: int
    seconds: float
    reverse_error: Optional[float]


def benchmark_solver(step, f, t, y, target, steps, exact, observe=None, reverse=False):
    """Compare against an endpoint and optionally monitor a vector of invariants."""
    if type(steps) is not int or steps < 1 or type(reverse) is not bool:
        raise ValueError("Invalid step count or reverse flag")
    t, target = _finite(t), _finite(target)
    h = _finite((target-t)/steps)
    if t+h == t or target-h == target:
        raise ValueError("Unresolvable time step")
    initial = _vector(y)
    reference = _vector(exact, len(initial))
    base = [] if observe is None else _vector(observe(initial[:]))
    drift = [0.0]*len(base)
    evaluations = 0

    def counted(s, x):
        nonlocal evaluations
        evaluations += 1
        return _vector(f(_finite(s), _vector(x, len(initial))), len(initial))

    state = initial[:]
    start = perf_counter()
    for i in range(steps):
        state = _vector(step(counted, _finite(t+i*h), state, h), len(initial))
        if base:
            for j, v in enumerate(_vector(observe(state[:]), len(base))):
                drift[j] = max(drift[j], _finite(abs(v-base[j])))
    seconds = perf_counter()-start
    error, size = _finite(dist(state, reference)), _finite(hypot(*reference))
    backward = None
    if reverse:
        back = state[:]
        for i in range(steps):
            back = _vector(step(f, _finite(target-i*h), back, -h), len(initial))
        backward = _finite(dist(back, initial))
    return Report(state, error, _finite(error/size) if size else None, drift, evaluations, seconds, backward)
