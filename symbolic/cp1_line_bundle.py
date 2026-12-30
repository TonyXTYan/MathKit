"""Independent symbolic CP1 reciprocal, metric, curvature and clutching reference."""
from pathlib import Path
import random,sys
from itertools import product
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from python import cp1_line_bundle as runtime
x,y,u,v,k=s.symbols('x y u v k',real=True)
r2=x*x+y*y;g=1/(1+r2)**2
W=s.Matrix([x/r2,-y/r2]);J=W.jacobian([x,y]);dw=s.simplify(J.det())
A=s.Matrix([-k*y/(1+r2),k*x/(1+r2)])
F=s.simplify(s.diff(A[1],x)-s.diff(A[0],y))
As=s.Matrix([-k*v/(1+u*u+v*v),k*u/(1+u*u+v*v)])
pull=s.simplify(J.T*As.subs({u:W[0],v:W[1]},simultaneous=True))
g_s=s.simplify(1/(1+W.dot(W))**2)
assert s.simplify(g_s*(J.T*J)-g*s.eye(2))==s.zeros(2)
assert s.simplify(F-2*k*g)==0
assert s.simplify(A-pull-s.Matrix([-k*y/r2,k*x/r2]))==s.zeros(2,1)
assert s.simplify(2*k*g_s*dw-F)==0
phi=-s.log(1+r2);K=s.simplify(-(s.diff(phi,x,2)+s.diff(phi,y,2))/g);assert K==4
r,R=s.symbols('r R',nonnegative=True)
cap_expr=s.integrate(2*k*r/(1+r*r)**2,(r,0,R));assert s.simplify(cap_expr-k*R**2/(1+R**2))==0
def integer_scaled(value,den):
    z=s.simplify(value*den)
    assert z.is_Integer
    return int(z)
def chart(a,b,d,kk):
    N=a*a+b*b;Q=d*d;D=N+Q;D2=D*D;N2=N*N
    sub={x:s.Rational(a,d),y:s.Rational(b,d),k:kk}
    metric=[integer_scaled(g.subs(sub),D2),D2]
    connection=[integer_scaled(z.subs(sub),D) for z in A]+[D]
    curvature=[integer_scaled(F.subs(sub),D2),D2]
    cap=integer_scaled(cap_expr.subs({k:kk,R:s.sqrt(s.Rational(N,Q))}),D)
    overlap=None
    if N:
        point=[integer_scaled(z.subs(sub),N) for z in W]+[N]
        derivative=[integer_scaled(J[0,0].subs(sub),N2),integer_scaled(J[1,0].subs(sub),N2),N2]
        jac=[integer_scaled(dw.subs(sub),N2),N2];gm=[integer_scaled(g_s.subs(sub),D2),D2]
        cm=[integer_scaled(z.subs({u:W[0],v:W[1]},simultaneous=True).subs(sub),D) for z in As]+[D]
        p=[integer_scaled(z.subs(sub),D*N2) for z in pull]+[D*N2]
        gauge=[integer_scaled(z.subs(sub),N) for z in (A-pull)]+[N];fm=[integer_scaled((2*k*g_s).subs(sub),D2),D2]
        overlap=dict(point=point,derivative=derivative,jacobianDet=jac,metric=gm,connection=cm,pulledConnection=p,gaugeDifference=gauge,curvature=fm)
    return dict(metric=metric,connection=connection,curvature=curvature,capFlux=[cap,D],complementFlux=[kk*D-cap,D],chernNumber=kk,gaussianCurvature=int(K),overlap=overlap)
def clutch(kk,n,o):
    if 2*abs(kk)>=n or not o:raise ValueError('alias')
    turns=[s.Rational(o*kk*j,n) for j in range(n+1)]
    phases=[int(n*(v-s.floor(v))) for v in turns]
    # Exact principal turn change of analytic monomial, independent of residue differences.
    t=s.Rational(o*kk,n);principal=t-s.floor(t+s.Rational(1,2))
    degree=int(n*principal)
    assert degree==o*kk
    return dict(phases=phases,increments=[int(n*principal)]*n,denominator=n,degree=degree)
def csv(a):return ','.join(map(str,a))
localkeys=('metric','connection','curvature','capFlux','complementFlux')
ovkeys=('point','derivative','jacobianDet','metric','connection','pulledConnection','gaugeDifference','curvature')
def generate():
    rng=random.Random(134);lines=[];c_count=w_count=reject=0
    cases=[(a,b,d,k) for a,b,d,k in product([-8,0,8],[-8,0,8],[1,8],[-4,0,4])]
    for _ in range(110):cases.append((rng.randint(-8,8),rng.randint(-8,8),rng.randint(1,8),rng.randint(-4,4)))
    for a,b,d,kk in cases:
        ref=chart(a,b,d,kk);assert runtime.cp1_chart_certificate(a,b,d,kk)==ref;c_count+=1
        local=[x for key in localkeys for x in ref[key]]+[ref['chernNumber'],ref['gaussianCurvature']]
        ov=ref['overlap'];lines.append('|'.join(['C',csv([a,b,d,kk]),csv(local),'-' if ov is None else csv([x for key in ovkeys for x in ov[key]])]))
    for kk,n,o in product(range(-4,5),range(3,33),[-1,1]):
        try:ref=clutch(kk,n,o)
        except ValueError:
            try:runtime.cp1_clutching_certificate(kk,n,o)
            except ValueError:reject+=1
            else:raise AssertionError('aliased sampling accepted')
            continue
        assert runtime.cp1_clutching_certificate(kk,n,o)==ref;w_count+=1
        if n in [3,5,7,9,16,32]:lines.append('|'.join(['W',csv([kk,n,o]),csv(ref['phases']),csv(ref['increments']),csv([ref['denominator'],ref['degree']])]))
    print('independent symbolic charts, monomial clutching, alias reject:',c_count,w_count,reject,'shared',len(lines))
    return '\n'.join(lines)+'\n'
if __name__=='__main__':Path('tests/fixtures/cp1-line-bundle.txt').write_text(generate())
