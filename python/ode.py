"""Fixed steps for the real vector system y′ = f(t, y). See docs/ode.md."""

from math import isfinite


def _finite(x):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError("Expected finite numbers throughout the step")
    return float(x)


def _vector(values, size=None):
    if not isinstance(values, (list, tuple)) or not values or (size is not None and len(values) != size):
        raise ValueError("Expected a non-empty vector with the same length as the state")
    return [_finite(v) for v in values]


def _step(f, t, state, h, fourth_order):
    if not callable(f):
        raise TypeError("Expected a derivative function")
    y = _vector(state)
    t, h = _finite(t), _finite(h)
    if h == 0:
        return y
    mid, end = t + h / 2, _finite(t + h)
    if mid == t or mid == end:
        raise ValueError("Time step is too small to resolve its midpoint")

    def slope(time, point):
        return _vector(f(time, point), len(y))

    def shift(dt, k):
        return [_finite(x + dt * v) for x, v in zip(y, k)]

    k1 = slope(t, y.copy())
    k2 = slope(mid, shift(h / 2, k1))
    if not fourth_order:
        return shift(h, k2)

    k3 = slope(mid, shift(h / 2, k2))
    k4 = slope(end, shift(h, k3))
    mean = [a / 6 + b / 3 + c / 3 + d / 6 for a, b, c, d in zip(k1, k2, k3, k4)]
    return shift(h, mean)


def midpoint_step(f, t, y, h):
    """Advance y from t to t + h by the explicit midpoint method (order two)."""
    return _step(f, t, y, h, fourth_order=False)


def rk4_step(f, t, y, h):
    """Advance y from t to t + h by classical Runge–Kutta (order four)."""
    return _step(f, t, y, h, fourth_order=True)
