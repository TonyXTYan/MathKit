"""Exact amplification, canonical defect and fixed-grid reference errors in SymPy."""
from time import perf_counter

from sympy import (Abs, I, Matrix, Max, Rational, conjugate, eye, log, simplify, sqrt,
                   symbols, sympify, zeros)


def stability_function(a, b, z):
    """Runge–Kutta amplification R(z) = 1 + z bᵀ(I−zA)⁻¹1."""
    a, b = Matrix(a), Matrix(b)
    if a.rows != a.cols or not a.rows or b.shape != (a.rows, 1):
        raise ValueError("Incompatible tableau")
    stages = (eye(a.rows)-z*a).inv()*Matrix.ones(a.rows, 1)
    return (1+z*b.dot(stages)).cancel()


def stability_response(step, re, im=0):
    def field(t, y):
        return Matrix([re*y[0]-im*y[1], im*y[0]+re*y[1]])
    x, y = step(field, 0, Matrix([1, 0]), 1)
    return x, y, sqrt(x**2+y**2)


def convergence_order(coarse, fine, ratio=2):
    a, b, r = (sympify(x, strict=True) for x in (coarse, fine, ratio))
    if a.is_nonpositive or b.is_nonpositive or (r-1).is_nonpositive:
        raise ValueError("Expected positive errors and ratio above one")
    return simplify(log(a/b)/log(r))


def symplectic_defect(matrix):
    m = Matrix(matrix)
    d = m.rows//2
    if d == 0 or m.shape != (2*d, 2*d):
        raise ValueError("Expected a nonempty square matrix of even order")
    j = zeros(2*d)
    j[:d, d:], j[d:, :d] = eye(d), -eye(d)
    return (m.T*j*m-j).applyfunc(simplify).norm()


def benchmark_solver(step, f, t, y, target, steps, exact, observe=None, reverse=False):
    """One exact symbolic comparison. Supply a step callable over column matrices."""
    if type(steps) is not int or steps <= 0 or target == t:
        raise ValueError("Expected a nonempty interval and a positive step count")
    initial, reference = Matrix(y), Matrix(exact)
    if not initial.rows or initial.cols != 1 or initial.shape != reference.shape:
        raise ValueError("Expected matching state and reference columns")
    h = (sympify(target)-t)/steps
    evaluations = 0

    def counted(time, point):
        nonlocal evaluations
        evaluations += 1
        return f(time, point)

    base = list(observe(initial)) if observe else []
    drift = [0]*len(base)
    state = initial.copy()
    start = perf_counter()
    for i in range(steps):
        state = Matrix(step(counted, t+i*h, state, h))
        if base:
            current = list(observe(state))
            if len(current) != len(base):
                raise ValueError("Changing invariant dimension")
            drift = [Max(d, Abs(a-b)) for d, a, b in zip(drift, current, base)]
    seconds = perf_counter()-start
    error, size = (state-reference).norm(), reference.norm()
    backward = None
    if reverse:
        back = state.copy()
        for i in range(steps):
            back = Matrix(step(f, target-i*h, back, -h))
        backward = (back-initial).norm()
    return dict(state=state, error=error, relative_error=None if size == 0 else error/size,
                peak_drift=drift, evaluations=evaluations, seconds=seconds, reverse_error=backward)


if __name__ == "__main__":
    z, t = symbols("z t", real=True)
    response = stability_function([[Rational(1, 2)]], [1], z)
    assert simplify(response - (2+z)/(2-z)) == 0
    assert simplify(response.subs(z, I*t)*conjugate(response.subs(z, I*t))) == 1
    assert symplectic_defect([[1, t], [0, 1]]) == 0
    assert symplectic_defect([[2, 0], [0, 1]]) == sqrt(2)
    assert convergence_order(4, 1) == 2
    def euler(f, time, x, h):
        return x+h*f(time, x)
    assert stability_response(euler, -1, 2) == (0, 2, 2)
    result = benchmark_solver(euler, lambda time, x: Matrix([x[1], -x[0]]), 0, [1, 0], 1, 2,
                              [0, 0], lambda x: [x.dot(x)], True)
    assert result["reverse_error"] == Rational(9, 16) == result["peak_drift"][0]
    print("Exact stability, drift and symplectic defect checked")
