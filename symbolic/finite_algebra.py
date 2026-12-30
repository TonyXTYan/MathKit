"""Independent finite algebra oracle via SymPy's permutations, Schreier-Sims,
orbits/conjugacy, exact integers, gcd and modular inverse."""
from pathlib import Path
from itertools import product
import sys
import sympy as sp
from sympy.combinatorics import Permutation, PermutationGroup
ROOT=Path(__file__).resolve().parents[1]
def csv(x):return ','.join('-' if z is None else str(z) for z in x)
def matrix(x):return ':'.join(csv(z) for z in x)
def truth(x):return '1' if x else '0'
def comp(p,q):return q*p # SymPy composes left-to-right
def ordered_group(n,gens):
    e=Permutation(list(range(n)));gs=[Permutation(g,size=n) for g in gens]
    G=PermutationGroup(*(gs or [e]))
    # Reference breadth-first order for indexing only; membership cross-checked
    # against independent Schreier-Sims enumeration.
    seen=[e];lookup={e:0}
    for p in seen:
        for q in gs:
            r=comp(p,q)
            if r not in lookup:lookup[r]=len(seen);seen.append(r)
    assert set(seen)==set(G.generate_schreier_sims())
    return G,seen,lookup
def canonical(classes):return sorted((sorted(set(c)) for c in classes),key=lambda r:r[0])
def group_sig(G,elts,idx):
    n=len(elts);t=[[idx[comp(p,q)] for q in elts] for p in elts]
    inv=[idx[p**-1] for p in elts]
    orbits=canonical(G.orbits())
    classes=canonical([[idx[p] for p in c] for c in G.conjugacy_classes()])
    assert G.order()==n
    return '~'.join([matrix(p.array_form for p in elts),matrix(t),csv(inv),matrix(orbits),matrix(classes),truth(G.is_abelian)])
def subgroup_sig(G,elts,idx,subset):
    if not subset:return '0~0~~~-' # no identity
    H=PermutationGroup(*(elts[i] for i in subset))
    if set(H.generate_schreier_sims())!={elts[i] for i in subset}:return '0~0~~~-'
    # SymPy subgroup check includes identity; explicitly reject if absent.
    if 0 not in subset:return '0~0~~~-'
    normal=H.is_normal(G);hs=[elts[i] for i in subset]
    left=canonical({tuple(sorted(idx[comp(p,h)] for h in hs)) for p in elts})
    right=canonical({tuple(sorted(idx[comp(h,p)] for h in hs)) for p in elts})
    quotient='-'
    assert len(left)*len(hs)==len(elts) and len(right)==len(left)
    if normal:
        assert left==right
        pos={a:i for i,c in enumerate(left) for a in c}
        t=[]
        for c in left:
            row=[]
            for d in left:
                results={pos[idx[comp(elts[x],elts[y])]] for x,y in product(c,d)}
                assert len(results)==1
                row.append(results.pop())
            t.append(row)
        quotient=matrix(t)
    return '~'.join(['1',truth(normal),matrix(left),matrix(right),quotient])
def inv(a,m):
    try:return int(sp.mod_inverse(a,m))
    except ValueError:return None
def build():
    rows=[]
    def row(k,a,b,c):rows.append('\t'.join([k,a,b,c]))
    cases=[(1,[]),(3,[]),(3,[[1,2,0]]),(3,[[1,2,0],[1,0,2]]),
           (4,[[1,2,3,0],[0,3,2,1]]),(4,[[1,0,3,2],[2,3,0,1]]),
           (4,[[1,2,0,3],[1,3,2,0]]),(4,[[1,2,3,0],[1,0,2,3]]),
           (5,[[1,2,3,4,0]]),(5,[[1,2,3,4,0],[1,0,2,3,4]])]
    for n,gs in cases:
        G,elts,idx=ordered_group(n,gs)
        arg=str(n)+';'+matrix(gs)
        row('group',arg,'',group_sig(G,elts,idx))
        candidates=[[],[0],list(range(len(elts)))]
        if len(elts)>1:candidates += [[1],[0,1]]
        if len(elts)>2:
            for p in elts[1:3]:
                H=PermutationGroup(p)
                candidates.append(sorted(idx[x] for x in H.generate_schreier_sims()))
            even=[i for i,p in enumerate(elts) if p.is_even];candidates.append(even)
        for sub in dict.fromkeys(tuple(c) for c in candidates):row('subgroup',arg,csv(sub),subgroup_sig(G,elts,idx,sub))
        if gs:
            p=Permutation(gs[0],size=n)
            q=Permutation(gs[-1],size=n)
            row('compose',csv(gs[0]),csv(gs[-1]),csv(comp(p,q).array_form))
            row('inverse',csv(gs[0]),'',csv((p**-1).array_form))
    for m in [2,3,4,5,6,8,9,12,17,64]:
        nums=[sp.Integer(i) for i in range(m)]
        inverses=[inv(a,m) for a in nums]
        units=[a for a,b in enumerate(inverses) if b is not None]
        is_field=bool(sp.isprime(m));assert is_field==all(i is not None for i in inverses[1:])
        row('ring',str(m),'','~'.join([matrix([[(a+b)%m for b in nums] for a in nums]),matrix([[(a*b)%m for b in nums] for a in nums]),csv(inverses),csv(units),truth(is_field)]))
        for a,b in [(-1000000,1000000),(-1,-2),(0,1),(1,0),(m-1,m+1),(m//2,3)]:
            x,y=sp.Integer(a)%m,sp.Integer(b)%m
            row('mod',csv([m,a,b]),'',csv([x,y,(x+y)%m,(x*y)%m,(-x)%m,sp.gcd(x,m),inv(x,m)]))
    for m in range(2,65):
        inverses=[inv(a,m) for a in range(m)]
        units=[a for a,b in enumerate(inverses) if b is not None]
        assert units==[a for a in range(m) if sp.gcd(a,m)==1]
        assert len(units)==sp.totient(m)
        field=bool(sp.isprime(m));assert field==all(i is not None for i in inverses[1:])
        row('ring-summary',str(m),'','~'.join([csv(inverses),csv(units),truth(field)]))
    for a,b in [(0,0),(0,1),(1,0),(-12,18),(1000000,999999),(832040,514229),(64,32),(27,36)]:
        row('gcd',csv([a,b]),'',str(sp.gcd(a,b)))
    return '\n'.join(rows)+'\n',len(rows)
if __name__=='__main__':
    s,n=build();p=ROOT/'tests/finite-algebra.tsv'
    if sys.argv[1:]==['--write-fixtures']:p.write_text(s)
    else:assert p.read_text()==s
    print(n,'independent SymPy exact cases')
