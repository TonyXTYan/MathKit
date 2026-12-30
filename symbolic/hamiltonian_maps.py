"""Independent SymPy reference for polynomial bracket, shear chain rule and oscillator."""
import sympy as s
from itertools import product
from pathlib import Path
import random
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from python import hamiltonian_maps as runtime
q,p=s.symbols('q p')
def bracket(f,g):
    F=sum(c*q**i*p**j for i,j,c in f);G=sum(c*q**i*p**j for i,j,c in g)
    return [[int(i),int(j),int(c)] for (i,j),c in s.Poly(s.diff(F,q)*s.diff(G,p)-s.diff(F,p)*s.diff(G,q),q,p).terms() if c]
def shear(a,b,k,n):
    update=s.Matrix([q+p+k*q*q,p+k*q*q]);jac=update.jacobian([q,p])
    x=s.Matrix([a,b]);J=s.eye(2);rows=[[a,b,1,0,0,1,2,1]]
    for _ in range(n):
        sub=dict(zip([q,p],x)); J=jac.subs(sub)*J;x=update.subs(sub,simultaneous=True)
        if any(abs(v)>1000000 for v in list(x)+list(J)):raise ValueError('cap')
        assert J.det()==1
        rows.append([*map(int,x),*map(int,J),int(s.trace(J.T*J)),1])
    ev=max((J.T*J).eigenvals(),key=lambda v:float(v))
    return rows,float(s.log(ev)/2/n) if n else None
def harmonic(a,b,n):
    # Derive KDK matrix independently from exact half-kick, drift, half-kick.
    h=s.Rational(1,2);K=s.Matrix([[1,0],[-h/2,1]]);D=s.Matrix([[1,h],[0,1]])
    V=K*D*K;E=s.eye(2)+h*s.Matrix([[0,1],[-1,0]])
    Q=s.diag(15,16);assert V.T*Q*V==Q and V.det()==1
    out=[]
    for M,d in [(V,32),(E,2)]:
        rows=[]
        for i in range(n+1):
            x,y=M**i*s.Matrix([a,b])*d**i;den=d**i
            rows.append(list(map(int,[x,y,den,x*x+y*y,2*den*den,15*x*x+16*y*y])))
        out.append(rows)
    return out
def flat(a):return ','.join(map(str,[v for row in a for v in row])) or '-'
def generate():
    rng=random.Random(130); lines=[]; counts=[0,0,0,0]
    cases=[([],[]),([[1,0,1]],[[0,1,1]]),([[0,1,1]],[[1,0,1]]),([[2,0,1],[0,2,1]],[[1,1,1]]),([[4,0,16]]*15,[[0,4,-16]]*15)]
    for _ in range(75):
        def make():
            out=[]
            for _ in range(rng.randrange(16)):
                i=rng.randrange(5);j=rng.randrange(5-i);out.append([i,j,rng.randint(-16,16)])
            return out
        cases.append((make(),make()))
    for f,g in cases:
        result=bracket(f,g);assert runtime.planar_poisson_bracket(f,g)==result
        lines.append('|'.join(['B',flat(f),flat(g),flat(result)]));counts[0]+=1
    for a,b,k,n in product(range(-2,3),range(-2,3),[-2,-1,0,1,2],[0,1,2,3,4,8]):
        try:r,e=shear(a,b,k,n)
        except ValueError:
            try:runtime.canonical_shear_orbit(a,b,k,n)
            except ValueError:pass
            else:raise AssertionError('cap not rejected')
            if counts[3]%11==0:lines.append('R|'+','.join(map(str,[a,b,k,n])))
            counts[3]+=1;continue
        actual=runtime.canonical_shear_orbit(a,b,k,n);assert actual['rows']==r
        assert (e is None and actual['finiteTimeLogStretch'] is None) or abs(actual['finiteTimeLogStretch']-e)<1e-12
        if counts[1]%9==0:lines.append('|'.join(['S',','.join(map(str,[a,b,k,n])),flat(r),'-' if e is None else format(e,'.17g')]))
        counts[1]+=1
    for a,b,n in product(range(-4,5),range(-4,5),range(5)):
        v,e=harmonic(a,b,n)
        actual=runtime.harmonic_step_certificate(a,b,n);assert actual=={'verlet':v,'euler':e}
        if counts[2]%9==0 or (abs(a)==4 and abs(b)==4 and n==4):lines.append('|'.join(['H',','.join(map(str,[a,b,n])),flat(v),flat(e)]))
        counts[2]+=1
    print('SymPy independent exact reference cases B,S,H,reject:',counts)
    return '\n'.join(lines)+'\n'
if __name__=='__main__':
    Path('tests/fixtures/hamiltonian-maps.txt').write_text(generate())
