"""Independent exact SymPy oracle using integration, Legendre polynomials,
rational arithmetic and strict symbolic inequalities."""
from pathlib import Path
import sys
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
x=s.Symbol('x',real=True)
D=2520
def csv(xs):return ','.join(str(v) for v in xs)
def poly(a):return sum(v*x**i for i,v in enumerate(a))
def padded(a):return [s.expand(a).coeff(x,i) for i in range(5)]
def integ(a,b):return s.integrate(s.expand(a*b),(x,0,1))
def build():
    rows=[]
    def row(k,a,b,result):rows.append('\t'.join([k,csv(a),str(b),str(result)]))
    eps=[(1,1),(2,1),(1,2),(1,3),(1,4),(2,8),(3,10),(1,10**6),(999999,10**6),(10**6,1)]
    for p,q in eps:
        e=s.Rational(p,q)
        n=int(s.floor(1/e))
        assert 1/s.Integer(n+1)<e and (n==0 or 1/s.Integer(n)>=e)
        row('reciprocal',[p,q],'',n)
        n=next(i for i in range(21) if s.Rational(1,2)**i<e)
        assert n==0 or s.Rational(1,2)**(n-1)>=e
        row('half-geometric',[p,q],'',n)
    for a,b,c,p,q in [(0,0,0,1,10),(0,2,0,1,4),(1,0,0,1,100),(-3,4,-2,1,7),(1000,-1000,-1000,1,10**6),(1,0,0,10,1),(0,0,1000,1000000,1),(0,-1,0,2,1),(2,3,4,1,1)]:
        L=abs(a)*(2*abs(c)+1)+abs(b)
        den=q*(L+1);out=(1,1) if p>=den else (p,den)
        d=s.Rational(*out);e=s.Rational(p,q)
        assert 0<d<=1 and L*d<e
        f=a*x*x+b*x
        for j in [-s.Rational(9,10),-s.Rational(1,2),0,s.Rational(1,3),s.Rational(9,10)]:
            assert abs(f.subs(x,c+j*d)-f.subs(x,c))<e
        row('delta',[a,b,c,p,q],'',csv(out))
    for a,b,p,q in [(0,1,1,2),(1,1,1,10**6),(1,2,1,10),(3,4,1,100),(999999,10**6,1,10**6),(0,10**6,1,10**6),(2,3,5,1),(3,3,4,5),(1,1000000,1,1000000)]:
        r=s.Rational(a,b);e=s.Rational(p,q)
        n=0 if r==1 else int(s.ceiling(1/(e*(1-r))))
        if r<1:
            assert 1/(1+n*(1-r))<e
            if n<1000:assert r**n<e
        row('pointwise',[a,b,p,q],'',csv([int(r==1),n]))
    for n in [1,2,3,10,100,10**6]:
        r=1-s.Rational(1,2*n)
        assert 0<=r<1 and 1-n*(1-r)==s.Rational(1,2)
        if n<=100:assert r**n>=s.Rational(1,2)
        row('nonuniform',[n],'',csv([2*n-1,2*n,1,2]))
    polys=[[0],[1],[0,1],[0,0,1],[-3,1,0,0,2],[1,-20,90,-140,70],[1000,-1000,1000,-1000,1000],[-1000,1000,-1000,1000,-1000]]
    B=[s.legendre(k,2*x-1).expand() for k in range(5)]
    for i,b in enumerate(B):
        for j,c in enumerate(B):assert integ(b,c)==(s.Rational(1,2*i+1) if i==j else 0)
    for i,a in enumerate(polys):
        b=polys[(i+3)%len(polys)]
        row('inner',a,csv(b),D*integ(poly(a),poly(b)))
        f=poly(a);norm=integ(f,f)
        for k in range(6):
            coeff=[integ(f,b)/integ(b,b) for b in B[:k]]
            g=s.expand(sum(c*b for c,b in zip(coeff,B[:k])))
            residual=s.expand(f-g);gNorm=integ(g,g);rNorm=integ(residual,residual)
            assert norm==gNorm+rNorm and gNorm>=0 and rNorm>=0
            orth=[integ(residual,b)*D**2 for b in B[:k]];assert all(z==0 for z in orth)
            if k==5:assert residual==0
            result=';'.join([csv(D*c for c in coeff),csv(D*z for z in padded(g)),csv(D*z for z in padded(residual)),
                             csv([D**3*norm,D**3*gNorm,D**3*rNorm]),csv(orth)])
            row('projection',a,k,result)
    return '\n'.join(rows)+'\n',len(rows)
if __name__=='__main__':
    result,n=build();path=ROOT/'tests/analysis-certificates.tsv'
    if sys.argv[1:]==['--write-fixtures']:path.write_text(result)
    else:assert path.read_text()==result
    print(n,'independent SymPy exact cases')
