"""Independent exact checks of periodic decay rates from the stencil matrix."""
from sympy import cos, eye, pi, prod, simplify, sin, symbols


def stencil(n):
    """Minus the unit-spaced periodic second difference. At n=2 the neighbours coincide."""
    if type(n) is not int or n < 2:
        raise ValueError("Expected at least two cells")
    a = 2 * eye(n)
    for j in range(n):
        a[j, (j - 1) % n] -= 1
        a[j, (j + 1) % n] -= 1
    return a


def check():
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
