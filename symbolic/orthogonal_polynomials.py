"""Independent exact polynomial, ODE, weighted moment and 80-digit mode reference."""
import sys, pathlib, json, math
import sympy as s
import mpmath as mp
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from python.orthogonal_polynomials import orthogonal_coefficients, orthogonal_jet, orthogonal_norm_squared, orthogonal_mode

x=s.symbols('x')
mp.mp.dps=80
out=[]
count=0
for f in ('hermite','laguerre'):
    polynomials=[s.Poly(s.hermite(n,x) if f=='hermite' else s.laguerre(n,x),x) for n in range(13)]
    for n,p in enumerate(polynomials):
        scale=1 if f=='hermite' else math.factorial(n)
        c=[int(p.nth(k)*scale) for k in range(n+1)]
        assert orthogonal_coefficients(f,n)==c
        assert s.expand((p.diff((x,2)).as_expr()-2*x*p.diff().as_expr()+2*n*p.as_expr()) if f=='hermite' else (x*p.diff((x,2)).as_expr()+(1-x)*p.diff().as_expr()+n*p.as_expr()))==0
        for m,q in enumerate(polynomials):
            # Exact Gaussian moments divided by sqrt(pi), or exponential moments.
            moments=lambda k: (0 if k%2 else s.factorial(k)/(4**(k//2)*s.factorial(k//2))) if f=='hermite' else s.factorial(k)
            integral=sum(v*moments(k[0]) for k,v in (p*q).terms())
            expected=(2**n*math.factorial(n) if f=='hermite' else 1) if m==n else 0
            assert integral==expected
            count+=1
        points=(-8,-3.25,-1.,-0.125,0.,0.125,1.,3.25,8.) if f=='hermite' else (0.,0.03125,0.125,0.5,1.,2.75,8.,17.5,32.)
        for z in points:
            zq=s.Rational(z)
            ref=[float(p.diff((x,k)).eval(zq)) if k else float(p.eval(zq)) for k in range(3)]
            # Exact independent absolute coefficient scale gives a cancellation-aware tolerance;
            # empirical recurrence checks use tighter absolute/relative tolerance when well-conditioned.
            tol=[max(2e-12, 5e-13*abs(v), 2e-15*float(sum(abs(a*zq**i[0]) for i,a in pp.terms()))) for v,pp in zip(ref,[p,p.diff(),p.diff((x,2))])]
            got=orthogonal_jet(f,n,z)
            assert all(abs(a-b)<=t for a,b,t in zip(got,ref,tol)),(f,n,z,got,ref,tol)
            norm=mp.power(2,n)*mp.factorial(n)*mp.sqrt(mp.pi) if f=='hermite' else mp.mpf(1)
            mode=mp.mpf(str(p.eval(zq).evalf(80)))*mp.exp(-mp.mpf(z)**2/2 if f=='hermite' else -mp.mpf(z)/2)/mp.sqrt(norm)
            mt=max(2e-12,tol[0]*float(mp.exp(-mp.mpf(z)**2/2 if f=='hermite' else -mp.mpf(z)/2)/mp.sqrt(norm)))
            assert abs(orthogonal_mode(f,n,z)-float(mode))<=mt
            out.append([f,n,z,c,*ref,*tol,float(norm),float(mode),mt])
            count+=1
path=pathlib.Path(__file__).resolve().parents[1]/'tests/special-functions/orthogonal-fixtures.tsv'
content=''.join('\t'.join(','.join(str(v) for v in a) if isinstance(a,list) else str(a) for a in row)+'\n' for row in out)
if '--write' in sys.argv:path.write_text(content)
else:assert path.read_text()==content,'Fixture drift'
print(f'{count} independent exact/high-precision cases ({len(out)} cross-language points)')
