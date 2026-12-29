"""Exact vector steps and Runge–Kutta order conditions in SymPy."""
from sympy import Matrix, Rational, diag, expand, factorial, ones, symbols, sympify, zeros

half = Rational(1, 2)
MIDPOINT = (Matrix([[0, 0], [half, 0]]), Matrix([0, 1]))
RK4 = (Matrix([[0, 0, 0, 0], [half, 0, 0, 0], [0, half, 0, 0], [0, 0, 1, 0]]),
       Matrix([1, 2, 2, 1]) / 6)


def step(tableau, f, t, y, h):
    """Apply a strictly lower-triangular tableau to a symbolic column vector."""
    a, b = tableau
    y, h = Matrix(y), sympify(h)
    if (y.cols != 1 or not y.rows or not b.rows or a.shape != (b.rows, b.rows)
            or b.cols != 1 or not a.is_lower or any(a.diagonal())):
        raise ValueError("Expected a nonempty column vector and an explicit tableau")
    c = a * ones(b.rows, 1)
    slopes = zeros(y.rows, b.rows)
    for i in range(b.rows):
        slopes[:, i] = Matrix(f(t + h*c[i], y + h*slopes*a.row(i).T))
    return y + h*slopes*b


def order_residuals(tableau):
    """Rooted-tree residuals grouped by order, through order four."""
    a, b = tableau
    c = a * ones(b.rows, 1)
    c2 = diag(*c) * c
    return [
        [sum(b) - 1],
        [b.dot(c) - half],
        [b.dot(c2) - Rational(1, 3), b.dot(a*c) - Rational(1, 6)],
        [b.dot(diag(*c)*c2) - Rational(1, 4), b.dot(diag(*c)*a*c) - Rational(1, 8),
         b.dot(a*c2) - Rational(1, 12), b.dot(a*a*c) - Rational(1, 24)],
    ]


if __name__ == "__main__":
    z = symbols("z")
    for method, order in [(MIDPOINT, 2), (RK4, 4)]:
        residuals = order_residuals(method)
        assert all(r == 0 for group in residuals[:order] for r in group)
        if order == 2:
            assert any(residuals[2])
        amplification = step(method, lambda t, y: y, 0, [1], z)[0]
        assert expand(amplification) == sum(z**i / factorial(i) for i in range(order+1))
        assert amplification.expand().coeff(z, order+1) == 0
        example = step(method, lambda t, y: [y[1], t-y[0]], 0, [1, 0], Rational(1, 10))
        print("Order", order, "amplification", expand(amplification), "sample", list(example))
