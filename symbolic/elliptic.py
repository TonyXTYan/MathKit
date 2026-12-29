"""SymPy expressions on the real branch. Symbolic moduli assume the stated domain."""

from sympy import Expr, Float, Rational, elliptic_e as _E, elliptic_k as _K, oo, sympify


def _modulus(x, lower):
    x = sympify(x, strict=True)
    if not isinstance(x, Expr) or x.is_real is False or x.is_finite is False:
        raise ValueError("Expected a finite real modulus")
    if (x - lower).is_negative or (1 - x).is_negative or (x.is_number and not x.is_real):
        raise ValueError("Modulus outside its real domain")
    # Preserve tiny complements before forming 1 − q².
    return Rational(x) if isinstance(x, Float) else x


def elliptic_k(k):
    """K for a real modulus k in [-1, 1]."""
    k = _modulus(k, -1)
    return oo if k**2 == 1 else _K(k**2)


def elliptic_e(k):
    """E for a real modulus k in [-1, 1]."""
    return _E(_modulus(k, -1)**2)


def elliptic_k_from_complement(q):
    """K for a complementary modulus q in [0, 1]."""
    q = _modulus(q, 0)
    if q == 0:
        return oo
    # Reflect the integration angle to protect subsequent numerical evaluation.
    if q.is_number and (2*q - 1).is_negative:
        return _K(1 - 1/q**2) / q
    return _K(1 - q**2)


if __name__ == "__main__":
    from sympy import diff, log, pi, simplify, sqrt, symbols

    k = symbols("k", positive=True)
    K, E = elliptic_k(k), elliptic_e(k)
    assert elliptic_k_from_complement(sqrt(1 - k**2)) == K
    assert simplify(k*diff(K, k) - E/(1 - k**2) + K) == 0
    assert simplify(k*diff(E, k) - E + K) == 0
    assert elliptic_k(0) == elliptic_e(0) == pi/2
    assert elliptic_k(-1) == elliptic_k_from_complement(0) == oo
    assert elliptic_e(1) == 1
    assert abs((elliptic_k_from_complement(Rational(1, 4)) - _K(Rational(15, 16))).evalf(40)) < 10**-35
    q = Rational(1, 10**20)
    assert abs((elliptic_k_from_complement(q) - log(4/q)).evalf(45)) < 10**-35
    assert elliptic_k_from_complement(1e-300).evalf().is_finite
    print("Modulus, derivative and endpoint checks passed")
