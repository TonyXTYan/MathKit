"""Separable systems q′ = drift(p), p′ = kick(q). See docs/symplectic.md."""
from math import isfinite
from typing import NamedTuple


class State(NamedTuple):
    q: list[float]
    p: list[float]


def _finite(x):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError("Expected finite numbers throughout the step")
    return float(x)


def _vector(values, size=None):
    if not isinstance(values, (list, tuple)) or not values or (size is not None and len(values) != size):
        raise ValueError("Expected non-empty vectors of equal length")
    return [_finite(x) for x in values]


def _method(stages):
    def step(drift, kick, q, p, h):
        if not callable(drift) or not callable(kick):
            raise TypeError("Expected drift and kick functions")
        q = _vector(q)
        p = _vector(p, len(q))
        h = _finite(h)
        if h == 0:
            return State(q, p)
        for kind, weight in stages:
            dt = _finite(weight*h)
            if dt == 0:
                raise ValueError("Step too small to resolve a stage")
            target = q if kind == "D" else p
            rate = _vector(drift(p.copy()) if kind == "D" else kick(q.copy()), len(q))
            for i, value in enumerate(rate):
                target[i] = _finite(target[i] + dt*value)
        return State(q, p)
    return step


symplectic_euler_kick_step = _method([("K", 1), ("D", 1)])
symplectic_euler_drift_step = _method([("D", 1), ("K", 1)])
position_verlet_step = _method([("D", 1/2), ("K", 1), ("D", 1/2)])
ruth3_step = _method([("K", 7/24), ("D", 2/3), ("K", 3/4),
                      ("D", -2/3), ("K", -1/24), ("D", 1)])


def _verlet(weights):
    """Combine adjacent half kicks when composing velocity Verlet steps."""
    stages = []
    previous = 0
    for w in weights:
        stages.extend([("K", (previous+w)/2), ("D", w)])
        previous = w
    return _method([*stages, ("K", previous/2)])


def _triple(weights, power):
    a = 1/(2 - 2**(1/power))
    return [scale*w for scale in (a, 1-2*a, a) for w in weights]


_fourth = _triple([1], 3)
velocity_verlet_step = _verlet([1])
yoshida4_step = _verlet(_fourth)
yoshida6_step = _verlet(_triple(_fourth, 5))
