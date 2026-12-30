"""Independent exact SymPy Toda Lax and KdV travelling-wave oracle."""
import random,sys
from pathlib import Path
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.integrable import toda_lax,kdv_soliton
def toda_symbolic(n):
    a=sp.symbols(f'a0:{n-1}');b=sp.symbols(f'b0:{n}')
    L=sp.diag(*b)
    for i,v in enumerate(a):L[i,i+1]=L[i+1,i]=v
    B=sp.zeros(n)
    for i,v in enumerate(a):B[i,i+1]=v;B[i+1,i]=-v
    # Independently derived Flaschka differential equations; no matrix
    # commutator implementation from the target ports is used.
    ad=[a[i]*(b[i+1]-b[i]) for i in range(n-1)]
    bd=[2*((a[i] if i<n-1 else 0)**2-(a[i-1] if i else 0)**2) for i in range(n)]
    D=sp.diag(*bd)
    for i,v in enumerate(ad):D[i,i+1]=D[i+1,i]=v
    assert sp.simplify(B*L-L*B-D)==sp.zeros(n)
    assert L.T==L and B.T==-B and D.T==D
    direction=lambda f:sp.expand(sum(sp.diff(f,x)*v for x,v in zip(a+b,ad+bd)))
    moments=[sp.expand(sp.trace(L**m)) for m in range(1,n+1)]
    det=sp.expand(L.det())
    assert all(direction(f)==0 for f in moments+[det])
    return a,b,L,B,D,ad,bd,moments,det
def toda_expected(a,b,s,ref):
    n=len(b);aa,bb,L,B,D,ad,bd,mom,det=ref
    sub=dict(zip(aa+bb,a+b))
    mat=lambda A:[[int(A[i,j].subs(sub)) for j in range(n)] for i in range(n)]
    return dict(L=mat(L),B=mat(B),Ldot=mat(D),aDot=[int(x.subs(sub)) for x in ad],bDot=[int(x.subs(sub)) for x in bd],scale=s,derivativeScale=s*s,
                moments=[[m,int(mom[m-1].subs(sub)),s**m,0,s**(m+1)] for m in range(1,n+1)],
                determinant=[int(det.subs(sub)),s**n,0,s**(n+1)])
def kdv_symbolic():
    k=sp.Symbol('k',positive=True);z=sp.Symbol('z',real=True)
    dx=lambda f:sp.expand(k*(1-z*z)*sp.diff(f,z))
    u=2*k*k*(1-z*z);ux=dx(u);uxx=dx(ux);uxxx=dx(uxx);ut=-4*k*k*ux;nonlinear=6*u*ux
    assert sp.expand(ut+nonlinear+uxxx)==0
    integrate=lambda f:sp.simplify(sp.integrate(sp.cancel(f/(k*(1-z*z))),(z,-1,1)))
    return k,z,[u,ux,uxx,uxxx,ut,nonlinear,sp.expand(ut+nonlinear+uxxx),4*k*k,integrate(u),integrate(u*u),integrate(ux*ux/2-u**3)]
def kdv_expected(p,q,s,ref):
    k,z,expr=ref;den=[s**4,s**6,s**8,s**10,s**8,s**10,s**10,s*s,s,3*s**3,5*s**5]
    sub={k:sp.Rational(p,s),z:sp.Rational(q,s)}
    out={}
    for key,e,d in zip(('u','ux','uxx','uxxx','ut','nonlinear','residual','speed','mass','l2','hamiltonian'),expr,den):
        value=sp.cancel(sp.sympify(e).subs(sub)*d);assert value.is_Integer
        out[key]=[int(value),d]
    return out
def main():
    rng=random.Random(140);lines=[];nt=nk=0
    arr=lambda x:','.join(map(str,x));flat=lambda x:sum(x,[])
    for n in (2,3,4):
        ref=toda_symbolic(n)
        cases=[([0]*(n-1),[0]*n,1),([100]*(n-1),[-100]*n,100),([-100]*(n-1),[100]*n,1),([100 if i%2==0 else -100 for i in range(n-1)],[-100 if i%2==0 else 100 for i in range(n)],100),([0 if i%2==0 else -100 for i in range(n-1)],list(range(n)),3)]
        cases += [([rng.randint(-100,100) for _ in range(n-1)],[rng.randint(-100,100) for _ in range(n)],rng.randint(1,100)) for _ in range(60)]
        for i,(a,b,s) in enumerate(cases):
            want=toda_expected(a,b,s,ref);got=toda_lax(a,b,s);assert got==want;nt+=1
            if i<5 or i%3==0:lines.append('|'.join(['toda',arr(a),arr(b),str(s),arr(flat(want['L'])),arr(flat(want['B'])),arr(flat(want['Ldot'])),arr(want['aDot']),arr(want['bDot']),arr(flat(want['moments'])),arr(want['determinant'])]))
    ref=kdv_symbolic()
    cases=[(p,q,s) for p in (1,7,20) for s in (1,2,7,20) for q in sorted(set((-s,-s+1,0,s-1,s)))]
    cases += [(rng.randint(1,20),q,s) for s in range(1,21) for q in (rng.randint(-s,s),)]
    for i,(p,q,s) in enumerate(cases):
        want=kdv_expected(p,q,s,ref);got=kdv_soliton(p,q,s);assert got==want;nk+=1
        if i%2==0 or abs(q)==s:lines.append('|'.join(['kdv',str(p),str(q),str(s),arr(flat(list(want.values())))]))
    print(f'Exact SymPy {nt} Toda cases + {nk} KdV cases; {len(lines)} portable fixtures; symbolic 2–4-site Lax/trace/det directional identities and KdV PDE/integrals')
    if '--write' in sys.argv:Path('tests/fixtures/integrable.txt').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
