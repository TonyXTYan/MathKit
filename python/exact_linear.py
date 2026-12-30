"""Exact, bounded rectangular reference systems and 2D maps."""
from fractions import Fraction


def _integer(x):
    if type(x) is not int or abs(x) > 1000:
        raise ValueError("Expected integer in [-1000,1000]")
    return Fraction(x)


def _matrix(a):
    if not isinstance(a, (list, tuple)) or not 1 <= len(a) <= 6:
        raise ValueError("Expected 1–6 rows")
    if not isinstance(a[0], (list, tuple)) or not 1 <= len(a[0]) <= 6:
        raise ValueError("Expected 1–6 columns")
    n = len(a[0])
    if any(not isinstance(r, (list, tuple)) or len(r) != n for r in a):
        raise ValueError("Expected rectangular matrix")
    return [[_integer(v) for v in r] for r in a]


def _vector(b, m):
    if not isinstance(b, (list, tuple)) or len(b) != m:
        raise ValueError("Expected matching right-hand side")
    return [_integer(x) for x in b]


def exact_linear_system(a, b):
    """Exact Gauss–Jordan, deterministic first nonzero pivot; indices are zero-based."""
    rows = _matrix(a)
    m, n = len(rows), len(rows[0])
    rhs = _vector(b, m)
    rows = [r+[rhs[i]]+[Fraction(i == j) for j in range(m)] for i, r in enumerate(rows)]
    pivots, operations = [], []
    k = 0
    for j in range(n):
        p = next((i for i in range(k,m) if rows[i][j]), None)
        if p is None:
            continue
        if p != k:
            operations.append(["swap",str(k),str(p)])
        rows[k], rows[p] = rows[p], rows[k]
        pivot = rows[k][j]
        if pivot != 1:
            operations.append(["scale",str(k),str(1/pivot)])
        rows[k] = [v/pivot for v in rows[k]]
        for i in range(m):
            if i != k and rows[i][j]:
                factor = rows[i][j]
                operations.append(["subtract",str(i),str(k),str(factor)])
                rows[i] = [v-factor*w for v,w in zip(rows[i], rows[k])]
        pivots.append(j)
        k += 1
        if k == m:
            break
    free = [j for j in range(n) if j not in pivots]
    bad = next((i for i,r in enumerate(rows) if not any(r[:n]) and r[n]), None)
    kernel = []
    for f in free:
        v = [Fraction(j == f) for j in range(n)]
        for i,j in enumerate(pivots):
            v[j] = -rows[i][f]
        kernel.append(list(map(str,v)))
    particular = [Fraction(0)]*n
    for i,j in enumerate(pivots):
        particular[j] = rows[i][n]
    return dict(rank=k,pivots=pivots,free=free,operations=operations,
                reduced=[list(map(str,r[:n+1])) for r in rows],
                left=[list(map(str,r[n+1:])) for r in rows],kernel=kernel,
                particular=list(map(str,particular)) if bad is None else None,
                witness=None if bad is None else list(map(str,rows[bad][n+1:])))


def exact_map2(a, v):
    a = _matrix(a)
    if len(a) != 2 or len(a[0]) != 2:
        raise ValueError("Expected 2 × 2 matrix")
    x = _vector(v,2)
    return dict(image=[str(sum(p*q for p,q in zip(r,x))) for r in a],
                determinant=str(a[0][0]*a[1][1]-a[0][1]*a[1][0]))
