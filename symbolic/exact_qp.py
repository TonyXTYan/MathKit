"""Independent exact SymPy active-face QP oracle with SciPy spot checks.
Default read-only verification; --write regenerates deterministic fixtures.
"""
from pathlib import Path
from itertools import product
from random import Random
import sys
import sympy as S
import numpy as np
from scipy.optimize import minimize
P=Path(__file__).resolve().parents[1]/'tests/numerical-analysis'
def vec(x):return ','.join(map(str,x))
def mat(x):return ';'.join(vec(r) for r in x)
def case(kind,Q,b,p1,p2=None):
    n=len(Q);A=S.Matrix(Q);B=S.Matrix(b);margin=min(Q[i][i]-sum(abs(Q[i][j]) for j in range(n) if i!=j) for i in range(n))
    prefix=[kind,mat(Q),vec(b),vec(p1) if kind=='b' else str(p1),vec(p2) if kind=='b' else '-']
    def infeasible(index='-'):return '|'.join(prefix+['infeasible',str(margin)]+['-']*11+[str(index)])
    valid=[]
    if kind=='b':
        l,h=p1,p2
        if any(a>z for a,z in zip(l,h)):return infeasible(next(i for i in range(n) if l[i]>h[i]))
        movable=[i for i in range(n) if l[i]!=h[i]]
        # Independent lexicographic product enumeration, all qualifying faces.
        for digits in product(range(3),repeat=len(movable)):
            states=['fixed']*n;x=S.Matrix(l);free=[];code=sum(v*3**k for k,v in enumerate(digits))
            for i,d in zip(movable,digits):
                states[i]=['free','lower','upper'][d]
                if d==0:free.append(i)
                elif d==2:x[i]=h[i]
            fixed=[i for i in range(n) if i not in free]
            if free:
                rhs=-B.extract(free,[0])-A.extract(free,fixed)*x.extract(fixed,[0]) if fixed else -B.extract(free,[0])
                z=A.extract(free,free).inv()*rhs
                for i,v in zip(free,z):x[i]=v
            g=A*x+B
            if any(x[i]<l[i] or x[i]>h[i] for i in range(n)):continue
            L=[max(g[i],0) if x[i]==l[i] else 0 for i in range(n)];U=[max(-g[i],0) if x[i]==h[i] else 0 for i in range(n)]
            if any(g[i]-L[i]+U[i]!=0 for i in range(n)):continue
            valid.append((code,x,g,L,U,states))
        code,x,g,L,U,states=min(valid,key=lambda r:r[0])
        assert all(r[1]==x for r in valid)
        active=['fixed' if x[i]==l[i]==h[i] else 'lower' if x[i]==l[i] else 'upper' if x[i]==h[i] else 'free' for i in range(n)]
        patterns=code+1;solves=sum(any((w//3**j)%3==0 for j in range(len(movable))) for w in range(patterns));d1=vec(L);d2=vec(U);pat=vec(states)
        constraints=[];bounds=list(zip(l,h));x0=np.array([(u+v)/2 for u,v in bounds])
    else:
        mass=p1
        if mass<0:return infeasible()
        if mass==0:
            x=S.zeros(n,1);g=B;lam=-min(g);mu=g+S.ones(n,1)*lam;free=[];patterns=1;solves=0
        else:
            for digits in product([0,1],repeat=n):
                F=[i for i,v in enumerate(digits) if v];mask=sum(v*2**i for i,v in enumerate(digits))
                if not F:continue
                m=len(F)
                # Independent equality elimination: solve KKT with symbolic equality constraint.
                y=S.symbols('y:'+str(m));lam0=S.Symbol('lam');eq=A.extract(F,F)*S.Matrix(y)+B.extract(F,[0])+lam0*S.ones(m,1)
                sol=S.solve(list(eq)+[sum(y)-mass],list(y)+[lam0],dict=True)[0]
                x=S.zeros(n,1)
                for i,z in zip(F,y):x[i]=sol[z]
                g=A*x+B;lam=sol[lam0];mu=g+S.ones(n,1)*lam
                if any(v<0 for v in x) or any(v<0 for v in mu) or any(x[i]*mu[i] for i in range(n)):continue
                valid.append((mask,x,g,lam,mu,F))
            mask,x,g,lam,mu,free=min(valid,key=lambda r:r[0]);assert all(r[1]==x for r in valid);patterns=solves=mask
        active=['positive' if v>0 else 'zero' for v in x];d1=str(lam);d2=vec(mu);pat=vec(free) or '_'
        constraints=[{'type':'eq','fun':lambda x:np.sum(x)-mass,'jac':lambda x:np.ones(n)}];bounds=[(0,mass)]*n;x0=np.full(n,mass/n)
    quad=(x.T*A*x)[0]/2;lin=(B.T*x)[0];obj=quad+lin
    # Compare against independent numerical optimizer when nontrivial; exact KKT remains oracle.
    if n>1 and (kind=='b' and any(u<v for u,v in bounds) or kind=='s' and p1>0):
        AA=np.array(Q,dtype=float);bb=np.array(b,dtype=float)
        res=minimize(lambda z:0.5*z@AA@z+bb@z,x0,jac=lambda z:AA@z+bb,bounds=bounds,constraints=constraints,method='SLSQP',options={'ftol':1e-10,'maxiter':300})
        assert abs(res.fun-float(obj))<=1e-6*max(1,abs(float(obj))), (res, obj)
    return '|'.join(prefix+['optimal',str(margin),vec(x),vec(g),d1,d2,vec(active),str(obj),str(quad),str(lin),str(patterns),str(solves),pat,'-'])
def cases():
    yield ('b',[[2,1],[1,2]],[-5,1],[0,0],[1,4])
    yield ('s',[[2,1],[1,2]],[-5,1],2)
    yield ('s',[[1,0],[0,1]],[2,-3],0)
    yield ('s',[[1]],[4],-1)
    yield ('b',[[1]],[0],[2],[1])
    yield ('b',[[1,0],[0,1]],[4,-5],[2,-3],[2,-3])
    yield ('b',[[1,0],[0,1]],[-1,0],[1,0],[2,4])
    yield ('s',[[1,0],[0,1]],[-1,0],1)
    yield ('s',[[1,0,0],[0,1,0],[0,0,1]],[0,0,0],1)
    yield ('b',[[16,-3,-3],[-3,16,3],[-3,3,16]],[64,-64,5],[-8,-8,-8],[8,8,8])
    yield ('s',[[16,-3,-3],[-3,16,3],[-3,3,16]],[64,-64,5],16)
    rng=Random(7630)
    for n in range(1,6):
        for j in range(5):
            A=[[0]*n for _ in range(n)]
            for i in range(n):
                for k in range(i):A[k][i]=A[i][k]=rng.randrange(-3,4)
            for i in range(n):A[i][i]=sum(abs(v) for v in A[i])+rng.randrange(1,5)
            b=[rng.randrange(-64,65) for _ in range(n)];lo=[rng.randrange(-8,4) for _ in range(n)];hi=[rng.randrange(a,9) for a in lo]
            yield ('b',A,b,lo,hi)
            yield ('s',A,b,rng.randrange(0,17))
if __name__=='__main__':
    rows=[case(*c) for c in cases()]
    for i in range(2):
        path=P/f'exact-qp-fixtures-{i+1}.txt';out='\n'.join(rows[i::2])+'\n'
        if '--write' in sys.argv:path.write_text(out)
        assert path.read_text()==out
    print(f'{len(rows)} independent exact SymPy QP fixtures and numerical objective checks verified')
