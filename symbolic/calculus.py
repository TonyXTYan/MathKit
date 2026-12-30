"""Independent exact SymPy reference for the shared calculus fixtures."""
from pathlib import Path
import sympy as s

x = s.Symbol("x", real=True)


def poly(a):
    return s.Poly(sum(s.Rational(c)*x**i for i,c in enumerate(a)), x).as_expr()


def jet(a, t):
    p = poly(a)
    return [s.diff(p, x, i).subs(x, t) for i in range(3)]


def integral(a, lo, hi):
    return s.integrate(poly(a), (x, lo, hi))


def newton_reference(nodes, values):
    # Independent symbolic interpolation, rather than the runtime in-place table.
    p = s.interpolate(list(zip(nodes, values)), x)
    basis = s.S.One
    remainder = p
    coeff = []
    for z in nodes:
        c = s.cancel(remainder / basis).subs(x, z)
        coeff.append(c)
        remainder = s.expand(remainder-c*basis)
        basis *= x-z
    assert remainder == 0
    return p, coeff


def quadrature_reference(a, lo, hi, n):
    p = poly(a)
    # Sum independent local panels (including repeated endpoints) exactly.
    h = (hi-lo)/n
    f = lambda t: p.subs(x,t)
    trap = sum(h*(f(lo+i*h)+f(lo+(i+1)*h))/2 for i in range(n))
    simp = sum(h*(f(lo+i*h)+4*f(lo+(i+1)*h)+f(lo+(i+2)*h))/3
               for i in range(0,n,2))
    return trap, simp


def fixture_rows():
    parse = lambda v: list(map(s.Rational, v.split(",")))
    path = Path(__file__).resolve().parents[1]/"tests"/"calculus-fixtures.tsv"
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        kind, *fields = line.split("\t")
        if kind == "poly":
            a,t,lo,hi,*want = fields
            got = jet(parse(a),s.Rational(t))+[integral(parse(a),s.Rational(lo),s.Rational(hi))]
            expected = list(map(s.Rational,want))
        elif kind == "interp":
            ns,vs,t,want_c,want_t = fields
            p, c = newton_reference(parse(ns),parse(vs))
            got = c+[p.subs(x,s.Rational(t))]
            expected = parse(want_c)+[s.Rational(want_t)]
        elif kind == "quad":
            a,lo,hi,n,u,v = fields
            got = list(quadrature_reference(parse(a),s.Rational(lo),s.Rational(hi),int(n)))
            expected = list(map(s.Rational,[u,v]))
        else:
            raise AssertionError(kind)
        # The fixture is a decimal rendering of an independent rational result.
        for a,b in zip(got,expected,strict=True):
            assert abs(a-b) <= s.Rational(1,10**15)*max(s.S.One,abs(a)), (line,a,b)
        yield kind


def check_under_resolution_references():
    # Exact binary64 inputs: the adverse affine middle point is 10^16+3
    # and cannot be represented, but both ideal-grid rules integrate it exactly.
    base, span = s.Integer(10)**16, s.Integer(6)
    a = [-base, s.S.One]
    assert quadrature_reference(a, base, base+span, 2) == (18, 18)
    assert quadrature_reference(a, base+span, base, 2) == (-18, -18)
    assert integral(a, base, base+span) == 18
    assert float(base+3) == float(base+4)  # the realised node is materially unequal.

    # Tiny input coefficients are exact rationals; primitive normalisation
    # underflows in binary64, although the integrals are order-one.
    unit = s.Rational(1, 2**1074)
    hi = s.Rational(*float(1e162).as_integer_ratio())
    for m, expected in ((1,2.4703282292062325),(3,7.410984687618697)):
        p = [s.S.Zero, m*unit]
        exact = integral(p, s.S.Zero, hi)
        assert exact == m*unit*hi**2/2
        assert abs(float(exact)-expected) < 1e-14
        assert integral(p, hi, s.S.Zero) == -exact

    # An ordinary-sized constant integral can hide subnormal weighted terms.
    width = s.Rational(*float(1e308).as_integer_ratio())
    tiny_normal = s.Rational(1, 2**1022)
    exact = integral([tiny_normal], s.S.Zero, width)
    assert exact == tiny_normal*width and 2 < exact < 3
    assert quadrature_reference([tiny_normal], s.S.Zero, width, 8) == (exact, exact)


if __name__ == "__main__":
    checked = list(fixture_rows())
    check_under_resolution_references()
    print(f"{len(checked)} exact calculus fixtures and adverse-scale references checked with SymPy")
