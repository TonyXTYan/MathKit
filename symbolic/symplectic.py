"""Separable Hamiltonian steps and exact noncommutative order checks in SymPy."""

from itertools import product
from math import factorial
from typing import NamedTuple

from sympy import Expr, Matrix, QQ, Rational, S, expand_mul, symbols, sympify


class State(NamedTuple):
    q: Matrix
    p: Matrix


def _stages(one, cube_root, fifth_root):
    """Construct the same stages over symbolic scalars or an exact algebraic field."""
    def triple(weights, root, power):
        # Rationalise 1/(2-root) using root**power = 2. With the denominators
        # removed, multiplication can collect powers of the two radicals.
        a = sum(2**(power-1-i)*root**i for i in range(power))/(2**power-2)
        return [scale*w for scale in (a, 1-2*a, a) for w in weights]

    def verlet(weights):
        stages = []
        previous = 0
        for w in weights:
            stages.extend([("K", (previous+w)/2), ("D", w)])
            previous = w
        return [*stages, ("K", previous/2)]

    fourth = triple([one], cube_root, 3)
    return (
        [("K", one), ("D", one)],
        [("D", one), ("K", one)],
        verlet([one]),
        [("D", one/2), ("K", one), ("D", one/2)],
        [("K", 7*one/24), ("D", 2*one/3), ("K", 3*one/4),
         ("D", -2*one/3), ("K", -one/24), ("D", one)],
        verlet(fourth),
        verlet(triple(fourth, fifth_root, 5)),
    )


def _real(x):
    if not isinstance(x, Expr) or x.has(S.NaN) or x.is_real is False or x.is_finite is False:
        raise ValueError("Expected a finite real expression")
    return x


def _vector(x, n=None):
    x = Matrix(x)
    if x.cols != 1 or not x.rows or (n is not None and x.rows != n):
        raise ValueError("Expected non-empty column vectors of equal length")
    for value in x:
        _real(value)
    return x


def _method(stages):
    def step(drift, kick, q, p, h):
        if not callable(drift) or not callable(kick):
            raise TypeError("Expected drift and kick functions")
        q = _vector(q)
        p = _vector(p, q.rows)
        h = _real(sympify(h, strict=True))
        if h.is_zero:
            return State(q, p)
        for kind, weight in stages:
            if kind == "D":
                q = _vector((q + weight*h*_vector(drift(p.copy()), q.rows)).applyfunc(expand_mul))
            else:
                p = _vector((p + weight*h*_vector(kick(q.copy()), p.rows)).applyfunc(expand_mul))
        return State(q, p)
    return step


(symplectic_euler_kick_step, symplectic_euler_drift_step, velocity_verlet_step,
 position_verlet_step, ruth3_step, yoshida4_step, yoshida6_step) = map(
    _method, _stages(S.One, 2**Rational(1, 3), 2**Rational(1, 5)))


def _series(stages, degree, field):
    # Multiply exp(weight h letter) in order. A word encodes its own degree.
    series = {"": field.one}
    for letter, weight in stages:
        next_series = series.copy()
        factors = [field.one]
        for i in range(1, degree+1):
            factors.append(factors[-1]*weight/i)
        for prefix, coefficient in series.items():
            for i in range(1, degree-len(prefix)+1):
                word = prefix + letter*i
                next_series[word] = next_series.get(word, field.zero) + coefficient*factors[i]
        series = next_series
    return series


if __name__ == "__main__":
    # The two positive roots lie in Q(z), where z = 2^(1/15).
    field = QQ.algebraic_field(2**Rational(1, 15))
    methods = _stages(field.one, field.unit**5, field.unit**3)
    for stages, order in zip(methods, (1, 1, 2, 2, 3, 4, 6)):
        series = _series(stages, order+1, field)
        # The exact flow exp(h(D+K)) has every length-m coefficient 1/m!.
        for m in range(1, order+2):
            exact = field.one/factorial(m)
            matched = all(series.get("".join(w), field.zero) == exact
                          for w in product("DK", repeat=m))
            assert matched == (m <= order)
    q, p, h = symbols("q p h", real=True)
    for step in (velocity_verlet_step, position_verlet_step, ruth3_step):
        state = step(lambda z: z, lambda z: -z, [q], [p], h)
        jacobian = Matrix([state.q[0], state.p[0]]).jacobian([q, p])
        assert jacobian.det().expand() == 1
    # Exercise the complete radical-valued step on the oscillator, not only
    # its formal coefficients. Compare to the exact solution at h = 1/5.
    from math import cos, hypot, sin
    state = yoshida6_step(lambda z: z, lambda z: -z, [1], [0], Rational(1, 5))
    assert hypot(float(state.q[0])-cos(0.2), float(state.p[0])+sin(0.2)) < 5e-7
    print("Exact splitting orders 1, 1, 2, 2, 3, 4, 6 and oscillator determinants checked")
