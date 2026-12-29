"""Exact explicit steps and embedded error expressions in SymPy."""
from sympy import Matrix, Rational as Q, expand, factorial, symbols, sympify, zeros

# Stage times, strict lower triangle, advancing weights, lower-order weights.
EULER = ([0], [[]],
    [1], [])

HEUN = ([0, 1], [[], [1]],
    [Q(1, 2), Q(1, 2)], [])

RALSTON = ([0, Q(2, 3)], [[], [Q(2, 3)]],
    [Q(1, 4), Q(3, 4)], [])

DOPRI5 = ([0, Q(1, 5), Q(3, 10), Q(4, 5), Q(8, 9), 1, 1], [
        [],
        [Q(1, 5)],
        [Q(3, 40), Q(9, 40)],
        [Q(44, 45), Q(-56, 15), Q(32, 9)],
        [Q(19372, 6561), Q(-25360, 2187), Q(64448, 6561), Q(-212, 729)],
        [Q(9017, 3168), Q(-355, 33), Q(46732, 5247), Q(49, 176), Q(-5103, 18656)],
        [Q(35, 384), 0, Q(500, 1113), Q(125, 192), Q(-2187, 6784), Q(11, 84)]
    ],
    [Q(35, 384), 0, Q(500, 1113), Q(125, 192), Q(-2187, 6784), Q(11, 84), 0],
    [Q(5179, 57600), 0, Q(7571, 16695), Q(393, 640), Q(-92097, 339200), Q(187, 2100), Q(1, 40)])

RKF45 = ([0, Q(1, 4), Q(3, 8), Q(12, 13), 1, Q(1, 2)], [
        [],
        [Q(1, 4)],
        [Q(3, 32), Q(9, 32)],
        [Q(1932, 2197), Q(-7200, 2197), Q(7296, 2197)],
        [Q(439, 216), -8, Q(3680, 513), Q(-845, 4104)],
        [Q(-8, 27), 2, Q(-3544, 2565), Q(1859, 4104), Q(-11, 40)]
    ],
    [Q(16, 135), 0, Q(6656, 12825), Q(28561, 56430), Q(-9, 50), Q(2, 55)],
    [Q(25, 216), 0, Q(1408, 2565), Q(2197, 4104), Q(-1, 5), 0])


def _step(table, f, t, y, h):
    t, y, h = sympify(t), Matrix(y), sympify(h)
    if y.cols != 1 or not y.rows:
        raise ValueError("Expected a non-empty column vector")

    def slope(s, point):
        v = Matrix(f(s, point))
        if v.shape != y.shape:
            raise ValueError("Derivative shape differs from state")
        return v

    if table == "bs":
        def midpoint(n):
            d = h/n
            left, right = y, y + d*slope(t, y)
            for j in range(1, n):
                left, right = right, left + 2*d*slope(t+j*d, right)
            return (left + right + d*slope(t+h, right))/2

        a, b, c = map(midpoint, (2, 4, 6))
        low = c + 4*(c-b)/5
        error = (low - (b + (b-a)/3))/8
        return low + error, error

    times, rows, high, low = table
    k = []
    zero = zeros(y.rows, 1)

    def increment(row):
        return h*sum((a*v for a, v in zip(row, k)), zero)

    for ci, row in zip(times, rows):
        k.append(slope(t + ci*h, y + increment(row)))
    error = increment([a-b for a, b in zip(high, low)]) if low else zero
    return y + increment(high), error


def euler_step(f, t, y, h):
    return _step(EULER, f, t, y, h)[0]


def heun_step(f, t, y, h):
    return _step(HEUN, f, t, y, h)[0]


def ralston_step(f, t, y, h):
    return _step(RALSTON, f, t, y, h)[0]


def embedded_step(f, t, y, h, method="dopri5"):
    """Return the higher-order state and high-minus-low difference for one trial."""
    if method not in ("dopri5", "rkf45", "bs"):
        raise ValueError("Unknown method")
    return _step({"dopri5": DOPRI5, "rkf45": RKF45, "bs": "bs"}[method], f, t, y, h)


if __name__ == "__main__":
    z = symbols("z")
    for times, rows, _, _ in [EULER, HEUN, RALSTON, DOPRI5, RKF45]:
        assert [sum(row) for row in rows] == times
    for step, expected in [(euler_step, 0), (heun_step, Q(1, 2)), (ralston_step, Q(1, 3))]:
        assert step(lambda t, y: [t**2], 0, [0], 1)[0] == expected
    for method, order in [("dopri5", 5), ("rkf45", 5), ("bs", 6)]:
        high, error = embedded_step(lambda t, y: y, 0, [1], z, method)
        for state, degree in [(high, order), (high-error, 4)]:
            poly = expand(state[0])
            assert all(poly.coeff(z, j) == 1/factorial(j) for j in range(degree+1))
            assert poly.coeff(z, degree+1) != 1/factorial(degree+1)
        # Non-autonomous polynomial forcing integrates exactly through degree p-1.
        exact = embedded_step(lambda t, y: [t**(order-1)], 0, [0], 1, method)[0]
        assert exact[0] == Q(1, order)
        print(method, "amplification", expand(high[0]), "error", expand(error[0]))
