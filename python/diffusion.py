"""Centred periodic diffusion with constant scalar diffusivity. See docs/diffusion.md."""
from math import isfinite, pi, sin
from typing import Callable, NamedTuple, Sequence, Tuple


def _number(x, *, positive=False):
    if type(x) not in (float, int) or x < 0 or (positive and x == 0):
        raise ValueError("Invalid diffusion scale")
    try:
        value = float(x)
    except OverflowError as exc:
        raise ValueError("Diffusion scale overflows") from exc
    if not isfinite(value):
        raise ValueError("Expected a finite number")
    return value


class Spectrum(NamedTuple):
    rate: Callable[[Sequence[int]], float]
    fastest: Tuple[int, ...]
    max_rate: float
    max_step: float


def periodic_diffusion(shape, spacing, diffusivity):
    """Return the decay spectrum and forward Euler step limit. Modes count from zero."""
    d = _number(diffusivity, positive=True)
    if not isinstance(shape, (tuple, list)) or not shape or not isinstance(spacing, (tuple, list)) \
            or len(spacing) != len(shape):
        raise ValueError("Specify one spacing per periodic axis")
    sizes = tuple(shape)
    if any(type(n) is not int or not 2 <= n < 2**53 for n in sizes):
        raise ValueError("Expected an integer cell count from 2 to 2**53 - 1")
    widths = [_number(h, positive=True) for h in spacing]
    weights = [_number(d / h / h, positive=True) for h in widths]

    def rate(mode):
        if not isinstance(mode, (tuple, list)) or len(mode) != len(sizes):
            raise ValueError("Wrong mode dimension")
        total = 0.0
        for k, n, w in zip(mode, sizes, weights):
            if type(k) is not int or not 0 <= k < n:
                raise ValueError("Mode outside the grid")
            if k:
                total += _number(w * (4 * sin(pi * (min(k, n-k) / n))**2), positive=True)
        return _number(total)

    fastest = tuple(n // 2 for n in sizes)
    maximum = rate(fastest)
    return Spectrum(rate, fastest, maximum, diffusion_step_limit(maximum))


def diffusion_step_limit(max_rate, method="euler"):
    """Largest stable modal step for the maximum decay rate on the grid."""
    if method not in ("euler", "heun", "rk4"):
        raise ValueError("Expected euler, heun or rk4")
    # The RK4 endpoint is the real root of x³ - 4x² + 12x - 24.
    radius = 2.785293563405282 if method == "rk4" else 2
    return _number(radius / _number(max_rate, positive=True), positive=True)


def diffusion_gain(rate, step, method="euler"):
    """Signed Fourier amplitude multiplier for one explicit step."""
    x = _number(_number(rate) * _number(step))
    if method == "euler":
        return 1 - x
    if method == "heun":
        return _number(1 + x * (x / 2 - 1), positive=True)
    if method == "rk4":
        return _number(1 + x * (x * (0.5 + x * ((x - 4) / 24)) - 1), positive=True)
    raise ValueError("Expected euler, heun or rk4")
