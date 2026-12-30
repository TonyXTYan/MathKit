"""Bounded exact finite permutation groups and modular arithmetic."""
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError('integer outside supported bounds')
    return x
def _perm(p,n):
    if not isinstance(p,(list,tuple)) or len(p)!=n:raise ValueError('wrong permutation degree')
    q=tuple(integer(x,0,n-1) for x in p)
    if len(set(q))!=n:raise ValueError('distinct permutation images required')
    return q
def _compose(p,q):return tuple(p[i] for i in q)
def _inverse(p):
    a=[0]*len(p)
    for i,j in enumerate(p):a[j]=i
    return tuple(a)
def permutation_compose(p,q):
    if not isinstance(p,(list,tuple)):raise ValueError('permutation required')
    n=integer(len(p),1,5);return list(_compose(_perm(p,n),_perm(q,n)))
def permutation_inverse(p):
    if not isinstance(p,(list,tuple)):raise ValueError('permutation required')
    return list(_inverse(_perm(p,integer(len(p),1,5))))
def _partition(n,cls):
    visited=set();out=[]
    for i in range(n):
        if i not in visited:
            c=sorted(set(cls(i)));visited.update(c);out.append(c)
    return out
def finite_permutation_group(n,generators):
    n=integer(n,1,5)
    if not isinstance(generators,(list,tuple)) or len(generators)>12:raise ValueError('at most twelve generators')
    gs=[_perm(g,n) for g in generators];elements=[tuple(range(n))];lookup={elements[0]:0}
    i=0
    while i<len(elements):
        for g in gs:
            q=_compose(elements[i],g)
            if q not in lookup:
                if len(elements)>=120:raise RuntimeError('closure bound')
                lookup[q]=len(elements);elements.append(q)
        i+=1
    table=[[lookup[_compose(p,q)] for q in elements] for p in elements]
    inverses=[lookup[_inverse(p)] for p in elements];size=len(elements)
    return dict(degree=n,elements=[list(p) for p in elements],table=table,identity=0,inverses=inverses,
      orbits=_partition(n,lambda i:[p[i] for p in elements]),
      conjugacyClasses=_partition(size,lambda i:[table[table[g][i]][inverses[g]] for g in range(size)]),
      abelian=all(table[i][j]==table[j][i] for i in range(size) for j in range(size)))
def finite_permutation_subgroup(n,generators,subset):
    group=finite_permutation_group(n,generators);t,inv=group['table'],group['inverses'];size=len(t)
    if not isinstance(subset,(list,tuple)) or len(subset)>size:raise ValueError('subgroup indices')
    h=[integer(i,0,size-1) for i in subset];H=set(h)
    if len(H)!=len(h):raise ValueError('duplicate subgroup index')
    if 0 not in H or not all(inv[i] in H and all(t[i][j] in H for j in h) for i in h):
        return dict(isSubgroup=False,normal=False,leftCosets=[],rightCosets=[],quotientTable=None)
    left=_partition(size,lambda g:[t[g][i] for i in h]);right=_partition(size,lambda g:[t[i][g] for i in h])
    normal=all(t[t[g][i]][inv[g]] in H for i in h for g in range(size))
    quotient=None
    if normal:
        idx={g:i for i,c in enumerate(left) for g in c}
        quotient=[[idx[t[c[0]][d[0]]] for d in left] for c in left]
    return dict(isSubgroup=True,normal=normal,leftCosets=left,rightCosets=right,quotientTable=quotient)
def exact_gcd(a,b):
    a,b=abs(integer(a,-10**6,10**6)),abs(integer(b,-10**6,10**6))
    while b:a,b=b,a%b
    return a
def _inverse_mod(a,m):
    return next((b for b in range(m) if a*b%m==1),None)
def modular_arithmetic(m,a,b):
    m=integer(m,2,64);a,b=integer(a,-10**6,10**6)%m,integer(b,-10**6,10**6)%m
    return dict(a=a,b=b,sum=(a+b)%m,product=a*b%m,negative=(-a)%m,gcd=exact_gcd(a,m),inverse=_inverse_mod(a,m))
def finite_modular_ring(m):
    m=integer(m,2,64);r=list(range(m));inv=[_inverse_mod(a,m) for a in r]
    return dict(modulus=m,add=[[(a+b)%m for b in r] for a in r],multiply=[[a*b%m for b in r] for a in r],
       inverses=inv,units=[a for a in r if inv[a] is not None],field=all(inv[a] is not None for a in r[1:]))
def check_finite_group_table(table,identity,inverses):
    if not isinstance(table,(list,tuple)):raise ValueError('table required')
    n=integer(len(table),1,120);e=integer(identity,0,n-1)
    def row(r):
        if not isinstance(r,(list,tuple)) or len(r)!=n:raise ValueError('table row length')
        return [integer(x,0,n-1) for x in r]
    t=[row(r) for r in table];inv=row(inverses)
    return all(t[e][a]==a and t[a][e]==a and t[inv[a]][a]==e and t[a][inv[a]]==e and
      all(t[t[a][b]][c]==t[a][t[b][c]] for b in range(n) for c in range(n)) for a in range(n))
