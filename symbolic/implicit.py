"""Exact Jacobians, Newton maps and implicit stage equations in SymPy."""
from sympy import Dummy, Matrix, Rational as Q, cancel, diff, linear_eq_to_matrix, sqrt, symbols, sympify


def _column(x, n=None):
    v = Matrix(x)
    if v.cols != 1 or not v.rows or (n is not None and v.rows != n):
        raise ValueError("Expected a non-empty column vector of the required size")
    return v


def solve_linear(a, b):
    """Exact solution for a generically nonsingular square matrix."""
    a = Matrix(a)
    if not a.is_square:
        raise ValueError("Expected a square matrix")
    return a.LUsolve(_column(b, a.rows))


def gradient(f, x):
    p = _column(x)
    value = f(p)
    return Matrix([diff(value, v) for v in p])


def jacobian(f, x):
    p = _column(x)
    return _column(f(p)).jacobian(p)


def hessian(f, x):
    return gradient(f, x).jacobian(_column(x))


def newton_map(f, x):
    """The exact undamped iteration x − J(x)⁻¹ F(x) on a symbolic column."""
    p = _column(x)
    return p - solve_linear(jacobian(f, p), f(p))


d = sqrt(3)/6
TABLES = {
    "be": ([1], [[1]], None),
    "midpoint": ([Q(1, 2)], [[Q(1, 2)]], [1]),
    "trapezoidal": ([1], [[Q(1, 2)]], None),
    "gl4": ([Q(1, 2)-d, Q(1, 2)+d],
            [[Q(1, 4), Q(1, 4)-d], [Q(1, 4)+d, Q(1, 4)]], [Q(1, 2), Q(1, 2)]),
    "radau3": ([Q(1, 3), 1], [[Q(5, 12), -Q(1, 12)], [Q(3, 4), Q(1, 4)]], None),
    "bdf2": ([1], [[Q(2, 3)]], None),
}


def stage_equations(method, f, t, y, h, previous=None):
    """Return the unknowns, residuals to set to zero and output expression."""
    t, y, h = sympify(t), _column(y), sympify(h)
    c, a, b = TABLES[method]
    base = y
    if method == "bdf2":
        base = y + (y - _column(previous, y.rows))/3
    if method == "trapezoidal":
        base = y + h*_column(f(t, y), y.rows)/2
    stages = [Matrix([Dummy("Y") for _ in y]) for _ in c]
    rates = Matrix.hstack(*[_column(f(t+time*h, p), y.rows) for time, p in zip(c, stages)])
    residuals = [p - base - h*rates*Matrix(row) for p, row in zip(stages, a)]
    output = stages[-1] if b is None else y + h*rates*Matrix(b)
    return Matrix.vstack(*stages), Matrix.vstack(*residuals), output


def implicit_step(method, f, t, y, h, previous=None):
    """Solve the stage equations exactly for a field affine in the state."""
    unknown, residual, output = stage_equations(method, f, t, y, h, previous)
    solution = solve_linear(*linear_eq_to_matrix(residual, *unknown))
    return output.xreplace(dict(zip(unknown, solution))).applyfunc(cancel)


if __name__ == "__main__":
    x, y, z = symbols("x y z")
    phi = lambda p: p[0]*p[1]**2
    assert gradient(phi, [x, y]) == Matrix([y**2, 2*x*y])
    assert hessian(phi, [x, y]) == Matrix([[0, 2*y], [2*y, 2*x]])
    assert newton_map(lambda p: [2*p[1]-4, p[0]+2*p[1]-7], [x, y]) == Matrix([3, 2])
    factors = [1/(1-z), (2+z)/(2-z), (2+z)/(2-z), (12+6*z+z*z)/(12-6*z+z*z),
               (6+2*z)/(6-4*z+z*z), (4-y)/(3-2*z)]
    for method, exact in zip(TABLES, factors):
        step = implicit_step(method, lambda t, p: z*p, 0, [1], 1, [y])
        assert cancel(step[0]-exact) == 0
    assert implicit_step("gl4", lambda t, p: [t**3], 0, [0], 1) == Matrix([Q(1, 4)])
    unknown, residual, _ = stage_equations("be", lambda t, p: [-p[0]**2], 0, [x], 1)
    assert residual[0] == unknown[0] - x + unknown[0]**2
    print("Exact derivatives, Newton map, stage equations and stability factors checked")
