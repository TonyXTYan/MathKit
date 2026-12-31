"""Independent exact stored-binary64 SymPy linear solve derivative oracle.
Default read-only checks fixtures; regenerate only on --write.
"""
from pathlib import Path
from random import Random
import sys,math
import sympy as S
D=Path(__file__).resolve().parents[1]/'tests'
def rat(x):
    n,d=float(x).as_integer_ratio();return S.Rational(n,d)
def mat(A):return S.Matrix([[rat(x) for x in r] for r in A])
def vec(b):return S.Matrix([rat(x) for x in b])
def f(v):return format(float(v),'.17g')
def csv(v):return ','.join(f(x) for x in v)
def flatten(A):return [v for r in A for v in r]
def solve(A,b,g,dA,db):
    n=len(A);M=mat(A);B=vec(b);G=vec(g);Dmat=mat(dA);DB=vec(db)
    X=M.inv()*B;L=M.T.inv()*G;DX=M.inv()*(DB-Dmat*X);DL=M.T.inv()*(-Dmat.T*L)
    GA=-L*X.T;HA=-DL*X.T-L*DX.T;obj=(G.T*X)[0];od=(G.T*DX)[0]
    assert od==(L.T*(DB-Dmat*X))[0]
    # Independent centered difference of actual exact solve and gradients with fixed output.
    t=S.Rational(1,10**6)
    if M.det()!=0:
        xp=(M+t*Dmat).inv()*(B+t*DB);xm=(M-t*Dmat).inv()*(B-t*DB)
        lp=(M+t*Dmat).T.inv()*G;lm=(M-t*Dmat).T.inv()*G
        dd=(xp-xm)/(2*t);hh=(-lp*xp.T+lm*xm.T)/(2*t)
        if n<=5:
            assert max(abs(float(a-b))/max(1,abs(float(b))) for a,b in zip(dd,DX))<1e-5
            assert max(abs(float(a-b))/max(1,abs(float(b))) for a,b in zip(hh,HA))<1e-5
    return '|'.join([str(n),csv(flatten(A)),csv(b),csv(g),csv(flatten(dA)),csv(db),csv(X),csv(L),csv(DX),csv(DL),csv(GA),csv(HA),f(obj),f(od)])
def cases():
    rng=Random(174);out=[]
    for n in range(1,9):
        for k in range(9):
            A=[[rng.randint(-3,3) for _ in range(n)] for _ in range(n)]
            for i in range(n):A[i][i]=sum(abs(A[i][j]) for j in range(n) if j!=i)+rng.randint(2,6)
            b=[rng.randint(-5,5) for _ in range(n)];g=[rng.randint(-5,5) for _ in range(n)];da=[[rng.randint(-3,3) for _ in range(n)] for _ in range(n)];db=[rng.randint(-5,5) for _ in range(n)]
            if k==0:da=[[0]*n for _ in range(n)];db=[0]*n
            if k==1:b=[0]*n;g=[0]*n
            if k==2:da=[[0]*n for _ in range(n)]
            if k==3:g=[0]*n
            if n==1 and k==3: b=[3];da=[[1]];db=[7]
            if k==4:A=[[x*1e20 for x in r] for r in A];b=[v*1e20 for v in b];da=[[x*1e20 for x in r] for r in da];db=[v*1e20 for v in db]
            if k==5:A=[[x*1e-20 for x in r] for r in A];b=[v*1e-20 for v in b];da=[[x*1e-20 for x in r] for r in da];db=[v*1e-20 for v in db]
            if k==6:A=[[v/7 for v in r] for r in A];da=[[x/11 for x in r] for r in da]
            # scalar narrow cases avoid truly vanishing directional RHS from nonzero cancelling operands
            if n==1 and k not in (0,1,2,3):b=[3*float(A[0][0])];db=[7*float(A[0][0])];da=[[float(A[0][0])/3]];g=[2.]
            out.append(solve(A,b,g,da,db))
    return out
if __name__=='__main__':
 rows=cases()
 for i in range(0,len(rows),24):
    p=D/f'solver-differentiation-{i//24+1}.txt';ss='\n'.join(rows[i:i+24])+'\n'
    if '--write' in sys.argv:p.write_text(ss)
    else:assert p.read_text()==ss,p
 print(f'{len(rows)} independent exact stored-input derivative and centered reference cases')
