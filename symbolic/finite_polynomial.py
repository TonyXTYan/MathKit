"""Independent exact SymPy polynomial/ref Groebner and finite extension oracle."""
import random
import sys
from pathlib import Path
from itertools import product
import sympy as S
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from finite_polynomial import polynomial_division,buchberger_certificate,quadratic_extension,PRIMES
x,y,t=S.symbols("x y t")
def poly(a,p):return S.Poly(sum(c*x**i*y**j for i,j,c in a),x,y,modulus=p)
def terms(a,p):return [[i,j,int(c)%p] for (i,j),c in a.terms(order='grlex') if c]
def zero(p):return poly([],p)
def leading(a):return a.terms(order='grlex')[0]
def monomial(i,j,c,p):return poly([[i,j,int(c)%p]],p)
def divide_ref(f,basis,p):
    h=f;r=zero(p);q=[zero(p) for _ in basis];steps=0
    while not h.is_zero:
        (i,j),c=leading(h)
        for k,g in enumerate(basis):
            (u,v),d=leading(g)
            if u<=i and v<=j:
                z=monomial(i-u,j-v,int(c)*pow(int(d)%p,-1,p),p)
                q[k]+=z;h-=z*g;break
        else:z=monomial(i,j,c,p);r+=z;h-=z
        steps+=1
    sq,sr=S.reduced(f.as_expr(),[g.as_expr() for g in basis],x,y,order='grlex',modulus=p)
    if f.is_zero and not sq:sq=[0]*len(basis)
    assert r==S.Poly(sr,x,y,modulus=p) and q==[S.Poly(g,x,y,modulus=p) for g in sq],(p,f,basis,q,r,sq,sr)
    assert sum((Q*g for Q,g in zip(q,basis)),r)==f
    return dict(quotients=[terms(a,p) for a in q],remainder=terms(r,p),steps=steps)
def ref_divide(p,dividend,divisors):
    f=poly(dividend,p);basis=[poly(g,p) for g in divisors]
    return dict(normalizedDividend=terms(f,p),normalizedDivisors=[terms(g,p) for g in basis],**divide_ref(f,basis,p))
def s_ref(a,b,p):
    (x,y),c=leading(a);(u,v),d=leading(b);X=max(x,u);Y=max(y,v)
    return monomial(X-x,Y-y,pow(int(c)%p,-1,p),p)*a-monomial(X-u,Y-v,pow(int(d)%p,-1,p),p)*b
def verify_buchberger(p,generators,target,r):
    initial=[poly(g,p) for g in generators];f=poly(target,p)
    assert r['normalizedGenerators']==[terms(g,p) for g in initial]
    scales=[pow(int(leading(g)[1])%p,-1,p) for g in initial]
    assert r['initialScales']==scales
    basis=[g*c for g,c in zip(initial,scales)]
    for c in r['construction']:
        i,j=c['pair'];s=s_ref(basis[i],basis[j],p);assert c['sPolynomial']==terms(s,p)
        d=divide_ref(s,basis,p);assert d=={k:c[k] for k in ('quotients','remainder','steps')}
        rem=poly(c['remainder'],p);assert not rem.is_zero
        scale=pow(int(leading(rem)[1])%p,-1,p);assert c['scaleFactor']==scale and c['addedIndex']==len(basis)
        basis.append(rem*scale)
    assert r['basis']==[terms(g,p) for g in basis]
    assert [c['pair'] for c in r['pairs']]==[[i,j] for j in range(len(basis)) for i in range(j)]
    for c in r['pairs']:
        i,j=c['pair'];s=s_ref(basis[i],basis[j],p);assert c['sPolynomial']==terms(s,p)
        d=divide_ref(s,basis,p);assert d=={k:c[k] for k in ('quotients','remainder','steps')} and d['remainder']==[]
    d=divide_ref(f,basis,p)
    assert r['normalizedTarget']==terms(f,p) and r['targetQuotients']==d['quotients'] and r['targetRemainder']==d['remainder'] and r['targetSteps']==d['steps'] and r['member']==(not d['remainder'])
    G=S.groebner([g.as_expr() for g in initial],x,y,order='grlex',modulus=p)
    B=S.groebner([g.as_expr() for g in basis],x,y,order='grlex',modulus=p)
    assert G==B
    assert terms(S.Poly(G.reduce(f.as_expr())[1],x,y,modulus=p),p)==r['targetRemainder']
def ref_quadratic(p,modulus,left,right):
    v,u=(z%p for z in modulus);m=S.Poly(t*t+u*t+v,t,modulus=p);assert m.is_irreducible
    def elem(a):return S.Poly(a[0]+a[1]*t,t,modulus=p)
    def out(a):return [int(a.nth(i))%p for i in (0,1)]
    def red(a):return a.rem(m)
    a=elem(left);b=elem(right);A=red(a**p);B=red(b**p);prod=red(a*b)
    tr=[red(a+A),red(b+B)];ns=[red(a*A),red(b*B),red(prod*red(prod**p))]
    assert all(z.degree()<=0 for z in tr+ns)
    ia=None if a.is_zero else out(a.invert(m));ib=None if b.is_zero else out(b.invert(m))
    return dict(modulus=[v,u,1],left=out(a),right=out(b),sum=out(red(a+b)),product=out(prod),leftConjugate=out(A),rightConjugate=out(B),leftFrobenius=out(A),rightFrobenius=out(B),traces=[out(z)[0] for z in tr],norms=[out(z)[0] for z in ns],leftInverse=ia,rightInverse=ib)
def csv(a):return ','.join(map(str,a))
def ps(a):return ';'.join(csv(v) for v in a) if a else '-'
def pss(a):return '~'.join(ps(v) for v in a)
def pc(c):return ':'.join([csv(c['pair']),ps(c['sPolynomial']),pss(c['quotients']),ps(c['remainder']),str(c['steps'])])
def cs(c):return '/'.join(pc(v)+':'+str(v['scaleFactor'])+':'+str(v['addedIndex']) for v in c) if c else '!'
def pcs(c):return '/'.join(pc(v) for v in c) if c else '!'
def rows_d(r):return [ps(r['normalizedDividend']),pss(r['normalizedDivisors']),pss(r['quotients']),ps(r['remainder']),str(r['steps'])]
def rows_b(r):return [pss(r['normalizedGenerators']),csv(r['initialScales']),pss(r['basis']),cs(r['construction']),pcs(r['pairs']),ps(r['normalizedTarget']),pss(r['targetQuotients']),ps(r['targetRemainder']),str(r['targetSteps']),str(int(r['member']))]
def rows_q(r):return [csv(r[k]) for k in ('modulus','left','right','sum','product','leftConjugate','rightConjugate','leftFrobenius','rightFrobenius','traces','norms')]+['null' if r[k] is None else csv(r[k]) for k in ('leftInverse','rightInverse')]
def cases():
    rng=random.Random(6661)
    def rp(p,d,n):
        return [[i,j,rng.randint(1-p,p-1)] for i,j in rng.sample([(i,j) for i in range(d+1) for j in range(d+1-i)],min(n,(d+1)*(d+2)//2))]
    for i in range(40):
        p=rng.choice(PRIMES);f=rp(p,6,rng.randint(0,12));g=[];count=rng.randint(1,4)
        while len(g)<count:
            a=rp(p,3,rng.randint(1,6))
            if not poly(a,p).is_zero:g.append(a)
        if i==0:p=2;f=[[2,0,1],[0,2,1]];g=[[[1,0,1],[0,1,1]]]
        if i==1:p=5;f=[[1,1,1],[1,1,-1],[0,0,3]];g=[[[0,0,2]]]
        if i==2:p=7;f=[];g=[[[1,0,1]]]
        expected=rows_d(ref_divide(p,f,g));assert rows_d(polynomial_division(p,f,g))==expected
        yield '|'.join(['D',str(p),ps(f),pss(g)]+expected)
    successes=0;attempts=0
    while successes<40:
        p=rng.choice(PRIMES);attempts+=1;g=[rp(p,2,rng.randint(2,4)) for _ in range(rng.randint(1,3))];f=rp(p,4,rng.randint(0,6))
        if any(poly(a,p).is_zero for a in g):continue
        if successes==0:p=2;g=[[[2,0,1],[0,1,-1]],[[1,1,1],[0,0,-1]]];f=[[0,3,1],[0,0,-1]]
        if successes==1:p=5;g=[[[1,0,2],[0,0,-1]],[[0,1,3],[0,0,1]]];f=[[1,1,1],[0,0,1]]
        if successes==2:p=3;g=[[[1,0,1]],[[0,1,1]]];f=[[0,0,1]]
        if successes==3:p=7;g=[[[0,0,3]],[[2,0,1]]];f=[[3,3,1]]
        if successes==4:p=11;g=[[[1,1,1],[0,0,-1]],[[0,2,1],[1,0,-1]]];f=[[0,3,1],[0,0,-1]]
        try:r=buchberger_certificate(p,g,f)
        except ValueError as e:
            if 'resource cap' in str(e) and successes>=5:continue
            raise
        verify_buchberger(p,g,f,r);successes+=1
        yield '|'.join(['B',str(p),pss(g),ps(f)]+rows_b(r))
    for i in range(40):
        p=rng.choice(PRIMES)
        while True:
            v,u=[rng.randrange(p) for _ in range(2)]
            if S.Poly(t*t+u*t+v,t,modulus=p).is_irreducible:break
        a=[rng.randint(1-p,p-1) for _ in range(2)];b=[rng.randint(1-p,p-1) for _ in range(2)]
        if i<4:p=2;v,u=1,1;a=[i%2,i//2];b=[0,1]
        expected=rows_q(ref_quadratic(p,[v,u],a,b));assert rows_q(quadratic_extension(p,[v,u],a,b))==expected
        yield '|'.join(['Q',str(p),csv([v,u]),csv(a),csv(b)]+expected)
def exhaustive_small():
    count=0;rejected=0
    for p in (2,3,5,7):
        for v,u in product(range(p),repeat=2):
            if not S.Poly(t*t+u*t+v,t,modulus=p).is_irreducible:
                try:quadratic_extension(p,[v,u],[1,0],[0,1])
                except ValueError:rejected+=1
                else:raise AssertionError("reducible accepted")
                continue
            for a in product(range(p),repeat=2):
                b=(1,1)
                assert rows_q(quadratic_extension(p,[v,u],a,b))==rows_q(ref_quadratic(p,[v,u],a,b));count+=1
    return count,rejected
if __name__=='__main__':
    output='\n'.join(cases())+'\n';path=Path(__file__).resolve().parents[1]/'tests/fixtures/finite-polynomial.txt'
    if '--write' in sys.argv:path.write_text(output)
    else:assert path.read_text()==output
    n,r=exhaustive_small();print(f'120 exact SymPy cases; {n} exhaustive small irreducible-quotient element cases and {r} reducible modulus rejections')
