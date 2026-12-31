"""Independent exact binary64-input trapezoid assembly and reference solves."""
from fractions import Fraction as F
from pathlib import Path
import argparse,random,math
import numpy as np
import sympy as sp
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
mp.mp.dps=85
def reference(kernel,f,T,lam,causal):
    n=len(f)-1;h=F(T)/n;L=F(lam);source=list(map(F,f));B=[]
    for i,r in enumerate(kernel):
        row=[F(0)]*(n+1)
        for j,v in enumerate(r):
            row[j]=F(0) if causal and i==0 else L*h*F(v)*(F(1,2) if j==0 or j==(i if causal else n) else 1)
        B.append(row)
    A=[[F(i==j)-v for j,v in enumerate(r)] for i,r in enumerate(B)]
    if n<=8:
        mat=sp.Matrix(A);y=mat.inv()*sp.Matrix(source);u=[F(v) for v in y];inv=mat.inv();cond=max(sum(map(abs,r)) for r in A)*max(sum(abs(F(inv[i,j])) for j in range(n+1)) for i in range(n+1))
    else:
        def mm(x):return mp.mpf(x.numerator)/x.denominator
        a=mp.matrix([[mm(v) for v in r] for r in A]);b=mp.matrix([mm(v) for v in source]);y=mp.lu_solve(a,b)
        u=[F(mp.nstr(v,80)) for v in y];cond=float(np.linalg.cond(np.array(A,dtype=float),np.inf))
    corr=[sum(v*w for v,w in zip(r,u)) for r in B];q=max(sum(map(abs,r)) for r in B);diag=[A[i][i] for i in range(n+1)]
    return u,corr,q,cond,diag
def csv(v):return ','.join(format(float(x),'.17g') for x in v)
def row(kernel,f,T,lam,causal):
    u,c,q,cond,diag=reference(kernel,f,T,lam,causal)
    return '|'.join(['V' if causal else 'F',repr(float(T)),repr(float(lam)),';'.join(csv(r) for r in kernel),csv(f),csv(u),csv(c),csv([q,cond]),csv(diag)])
def manufactured(n,causal,lam=.125):
    x=[i/n for i in range(n+1)];K=[[a+2*b+a*b for b in x[:i+1] if causal] if causal else [a+2*b+a*b for b in x] for i,a in enumerate(x)]
    def force(v):
        end=v if causal else 1.
        A=end+end**2/2+end**3/3;B=end**2/2+end**3/3+end**4/4
        return 1+v+v*v-lam*(v*A+(2+v)*B)
    return K,[force(v) for v in x],[1+v+v*v for v in x]
def cases():
    r=random.Random(483163)
    for causal in [False,True]:
        for n in [2,3,4,6,8,12,16,24]:
            for j in range(3):
                T=[.125,1.,2.][j];lam=[-.5,.125,-.25][j];scale=[1e-80,1.,1e80][j]
                K=[[r.randrange(-8,9)/16 for _ in range(i+1 if causal else n+1)] for i in range(n+1)];f=[scale*r.randrange(-4,5) for _ in range(n+1)]
                yield row(K,f,T,lam,causal)
        for n in [2,4,8,16]:
            K,f,ex=manufactured(n,causal);yield row(K,f,1.,.125,causal)
        for n in [2,6,12]:
            K=[[1.]*(i+1 if causal else n+1) for i in range(n+1)];f=[1.]*(n+1);yield row(K,f,1.,-2.,causal)
        for lam in [0.,1e-99,1e-100]:
            n=4;K=[[1e-100]*(i+1 if causal else n+1) for i in range(n+1)];f=[1e100]*5;yield row(K,f,1.,lam,causal)
        for d in [2**-10,2**-20,2**-30]:
            n=4;K=[[0.]*(i+1 if causal else n+1) for i in range(n+1)];K[2][2]=(2*n if causal else n)*(1-d);f=[1.]*(n+1);yield row(K,f,1.,1.,causal)
def symbolic_checks():
    x,t=sp.symbols('x t',real=True);u=1+t+t*t;K=x+2*t+x*t
    for e in [sp.Integer(1),x]:
        A=e+e**2/2+e**3/3;B=e**2/2+e**3/3+e**4/4
        assert sp.simplify(sp.integrate(K*u,(t,0,e))-(x*A+(2+x)*B))==0
    # Exact trapezoidal error on a quadratic on each cell.
    h,a,b,c,d=sp.symbols('h a b c d',real=True)
    p=a+b*t+c*t*t
    assert sp.simplify(h*(p.subs(t,d)+p.subs(t,d+h))/2-sp.integrate(p,(t,d,d+h))-c*h**3/6)==0
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--write',action='store_true');args=ap.parse_args();symbolic_checks();r=list(cases());groups=[];cur=[]
    for line in r:
        if cur and sum(len(v)+1 for v in cur)+len(line)>18000:groups.append(cur);cur=[]
        cur.append(line)
    if cur:groups.append(cur)
    for i,g in enumerate(groups,1):
        p=ROOT/'tests'/'fixtures'/f'integral-equations-{i:02}.tsv';data='\n'.join(g)+'\n'
        if args.write:p.write_text(data)
        else:assert p.read_text()==data,p
    assert len(list((ROOT/'tests'/'fixtures').glob('integral-equations-*.tsv')))==len(groups)
    print(len(r),'independent rational assembly/solve cases',len(groups),'fixtures; 3 symbolic continuum/quadrature identities')
if __name__=='__main__':main()
