"""Independent exact checks of periodic decay rates from the stencil matrix."""
from math import inf, nextafter

from sympy import Rational, cos, eye, pi, prod, simplify, sin, symbols


def stencil(n):
    """Minus the unit-spaced periodic second difference. At n=2 the neighbours coincide."""
    if type(n) is not int or n < 2:
        raise ValueError("Expected at least two cells")
    a = 2 * eye(n)
    for j in range(n):
        a[j, (j - 1) % n] -= 1
        a[j, (j + 1) % n] -= 1
    return a


def check_runge_kutta():
    x = symbols("x", real=True)
    k1 = -x
    predictor = -x*(1+k1)
    heun = 1 + (k1+predictor)/2
    k2 = -x*(1+k1/2)
    k3 = -x*(1+k2/2)
    k4 = -x*(1+k3)
    rk4 = 1 + (k1 + 2*k2 + 2*k3 + k4)/6
    assert simplify(heun - (1 + x*(x/2-1))) == 0
    assert simplify(rk4 - (1 + x*(x*(Rational(1, 2) + x*((x-4)/24))-1))) == 0
    assert simplify(24*rk4 - (x**2 - 2*x)**2 - 8*(x-Rational(3, 2))**2 - 6) == 0

    # Exact signs at the midpoints to adjacent binary64 values certify the
    # nearest float. The cubic is strictly increasing over the real line.
    cubic = x**3 - 4*x**2 + 12*x - 24
    assert simplify(24*(rk4-1) - x*cubic) == 0
    assert simplify(3*cubic.diff(x) - ((3*x-4)**2 + 20)) == 0
    radius = 2.785293563405282
    lo = (Rational(nextafter(radius, 0)) + Rational(radius))/2
    hi = (Rational(nextafter(radius, inf)) + Rational(radius))/2
    assert cubic.subs(x, lo) < 0 < cubic.subs(x, hi)


def check():
    check_runge_kutta()
    theta, phase, t = symbols("theta phase t", real=True)
    rate = symbols("rate")
    delta = cos(phase + 2*theta) + cos(phase - 2*theta) - 2*cos(phase)
    assert simplify(delta + 4*sin(theta)**2*cos(phase)) == 0
    for n in range(2, 7):
        rates = [4*sin(pi*k/n)**2 for k in range(n)]
        polynomial = stencil(n).charpoly(rate).as_expr()
        assert simplify(polynomial - prod(rate - r for r in rates)) == 0
        limit = 2 / rates[n//2]
        assert simplify((1 - t*rates[n//2]).subs(t, limit) + 1) == 0


if __name__ == "__main__":
    check()
    print("Periodic diffusion identities checked")
