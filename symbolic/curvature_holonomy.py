"""Independent SymPy exact Levi-Civita tensor and line-integral oracle."""
import random
import sys
from pathlib import Path
import sympy as S
from sympy import Matrix,Rational
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from curvature_holonomy import warped_metric,warped_parallel_transport,gauge_holonomy
x,y,t=S.symbols('x y t')
xyz=(x,y)
def fmt(v):
    if v is None:return 'null'
    if isinstance(v,bool):return '1' if v else '0'
    return str(v)
def rows(d):return [','.join(fmt(a) for a in (v if isinstance(v,list) else [v])) for v in d.values()]
def ref_metric(f,n,s):
    w=Matrix(f).dot(Matrix([1,x,x*x]));metric=S.diag(1,w*w);inverse=metric.inv()
    C=[[[S.simplify(sum(inverse[i,m]*(S.diff(metric[m,k],xyz[j])+S.diff(metric[m,j],xyz[k])-S.diff(metric[j,k],xyz[m]))/2 for m in range(2))) for k in range(2)] for j in range(2)] for i in range(2)]
    R=[[[[S.simplify(S.diff(C[i][l][j],xyz[k])-S.diff(C[i][k][j],xyz[l])+sum(C[i][k][m]*C[m][l][j]-C[i][l][m]*C[m][k][j] for m in range(2))) for l in range(2)] for k in range(2)] for j in range(2)] for i in range(2)]
    ric=Matrix(2,2,lambda j,l:S.simplify(sum(R[i][j][i][l] for i in range(2))))
    scalar=S.simplify(S.trace(inverse*ric))
    lower=S.simplify(sum(metric[0,i]*R[i][1][0][1] for i in range(2)))
    gauss=S.simplify(lower/metric.det())
    # Metric compatibility for all indices, not just the displayed yy term.
    for k in range(2):
        for i in range(2):
            for j in range(2):
                assert S.simplify(S.diff(metric[i,j],xyz[k])-sum(C[m][k][i]*metric[m,j]+C[m][k][j]*metric[i,m] for m in range(2)))==0
    assert S.simplify(scalar-2*gauss)==0
    z=Rational(n,s);at=lambda e:S.simplify(e.subs(x,z))
    return dict(warp=at(w),warpPrime=at(S.diff(w,x)),warpSecond=at(S.diff(w,x,2)),metric=list(metric.subs(x,z)),inverseMetric=list(inverse.subs(x,z)),
        christoffel=[at(C[i][j][k]) for i in range(2) for j in range(2) for k in range(2)],riemannXYXY=at(lower),
        ricci=list(ric.subs(x,z)),gaussian=at(gauss),scalar=at(scalar),metricYYDerivative=at(S.diff(metric[1,1],x)),metricYYConnectionTerm=at(2*C[1][0][1]*metric[1,1]))
def coords(p,s):return [Matrix([Rational(z,s) for z in v]) for v in p]
def evaluate(form,p,q):
    d=q-p;line=p+t*d
    return S.integrate(form.subs(dict(zip(xyz,line)),simultaneous=True).dot(d),(t,0,1))
def integrals(form,points):return [evaluate(form,p,q) for p,q in zip(points,points[1:])]
def area(points):return sum(integrals(Matrix([-y/2,x/2]),points))
def ref_transport(f,p,s):
    points=coords(p,s);w=f[0]+f[1]*x+f[2]*x*x
    # Connection of the positive orthonormal frame: angle rate = -f'(x) dy.
    angles=integrals(Matrix([0,-S.diff(w,x)]),points);closed=points[0]==points[-1]
    ar=area(points) if closed else None;flux=-S.diff(w,x,2)*ar if closed else None
    if closed:assert sum(angles)==flux
    return dict(closed=closed,edgeAngles=angles,angle=sum(angles),signedArea=ar,curvatureFlux=flux)
def ref_gauge(a,g,p,s):
    points=coords(p,s);basis=Matrix([1,x,y]);A=Matrix([Matrix(a[:3]).dot(basis),Matrix(a[3:]).dot(basis)]);chi=Matrix(g).dot(Matrix([1,x,y,x*x,x*y,y*y]))
    B=A+Matrix([S.diff(chi,x),S.diff(chi,y)])
    coefficients=[S.Poly(z,x,y).coeff_monomial(m) for z in B for m in (1,x,y)]
    c=S.diff(A[1],x)-S.diff(A[0],y);d=S.diff(B[1],x)-S.diff(B[0],y);assert c==d
    pa=integrals(A,points);pb=integrals(B,points)
    delta=chi.subs(dict(zip(xyz,points[-1])),simultaneous=True)-chi.subs(dict(zip(xyz,points[0])),simultaneous=True)
    assert sum(pb)-sum(pa)==delta
    for i,(r,s_) in enumerate(zip(pa,pb)):
        assert s_-r==chi.subs(dict(zip(xyz,points[i+1])),simultaneous=True)-chi.subs(dict(zip(xyz,points[i])),simultaneous=True)
    closed=points[0]==points[-1];ar=area(points) if closed else None;flux=c*ar if closed else None
    if closed:assert sum(pa)==flux
    return dict(closed=closed,connectionAfter=coefficients,edgePhases=pa,gaugedEdgePhases=pb,phase=sum(pa),gaugedPhase=sum(pb),gaugeEndpointDifference=delta,curvature=c,gaugedCurvature=d,signedArea=ar,curvatureFlux=flux)
def fixture_cases():
    rng=random.Random(5460)
    vec=lambda n,b:[rng.randint(-b,b) for _ in range(n)]
    for i in range(50):
        s=rng.randint(1,16);n=rng.randint(-16*s,16*s)
        while True:
            f=vec(3,16)
            if f[0]*s*s+f[1]*n*s+f[2]*n*n>0:break
        if i<6:
            f,n,s=[([1,0,0],0,1),([0,1,0],1,16),([1,0,1],-256,16),([16,16,16],256,16),([16,0,-1],1,1),([1,-1,0],15,16)][i]
        yield 'M',[f,n,s],warped_metric,ref_metric
    for i in range(50):
        s=rng.randint(1,16)
        while True:
            f=[rng.randint(1,16),rng.randint(-8,8),rng.randint(1,16)]
            if 4*f[0]*f[2]-f[1]*f[1]>0:break
        p=[vec(2,16*s) for _ in range(32 if i==49 else rng.randint(2,8))]
        if i%2==0 or i==49:p.append(p[0])
        if i<6:
            f=[1,0,1];s=2;p=[[0,0],[2,0],[2,2],[0,2],[0,0]]
            if i==1:p=list(reversed(p))
            if i==2:p=p[:-1]
            if i==3:p=[[0,0],[1,1],[0,0]]
            if i==4:f=[0,1,0];p=[[1,0],[2,0],[2,2],[1,2],[1,0]]
            if i==5:f=[16,0,-1];p=[[0,0],[2,2],[0,0]]
        if i==6:f=[-1,0,1];s=16;p=[[17,0],[32,0],[32,16],[17,16],[17,0]]
        if i==7:f=[1,-2,1];s=16;p=[[17,0],[18,17],[17,32],[17,0]]
        if i==8:f=[1,2,1];s=16;p=[[-17,0],[-18,17],[-17,32],[-17,0]]
        if i==9:f=[1,2,1];s=16;p=[[-15,0],[-14,17],[-15,32],[-15,0]]
        yield 'P',[f,p,s],warped_parallel_transport,ref_transport
    for i in range(50):
        s=rng.randint(1,16);a=vec(6,16);g=vec(6,16);p=[vec(2,16*s) for _ in range(32 if i==49 else rng.randint(2,8))]
        if i%2==0 or i==49:p.append(p[0])
        if i<5:
            a=[0,0,0,0,1,0];g=[1,2,-3,4,5,-6];s=1;p=[[0,0],[1,0],[1,1],[0,1],[0,0]]
            if i==1:p=list(reversed(p))
            if i==2:p=p[:-1]
            if i==3:p=[[0,0],[1,1],[0,1],[1,0],[0,0]]
            if i==4:p=[[1,1],[1,1]]
        yield 'G',[a,g,p,s],gauge_holonomy,ref_gauge
def inp(a):
    if isinstance(a,list) and a and isinstance(a[0],list):a=[v for p in a for v in p]
    return ','.join(map(str,a)) if isinstance(a,list) else str(a)
if __name__=='__main__':
    data=[]
    for kind,args,backend,ref in fixture_cases():
        expected=rows(ref(*args));actual=rows(backend(*args));assert actual==expected,(kind,args,actual,expected)
        data.append('|'.join([kind]+[inp(a) for a in args]+expected))
    output='\n'.join(data)+'\n';path=Path(__file__).resolve().parents[1]/'tests/fixtures/curvature-holonomy.txt'
    if '--write' in sys.argv:path.write_text(output)
    else:assert path.read_text()==output
    print('150 independent exact SymPy metric/transport/gauge cases, all tensor and line-integral certificates')
