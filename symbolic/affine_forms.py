"""Independent SymPy exact chart/affine differential-form oracle."""
import random
import sys
from pathlib import Path
import sympy as s
from sympy import Matrix, Poly
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from affine_forms import affine_chart_geometry,affine_chart_transition,affine_exterior_forms
x,y,t=s.symbols('x y t')
variables=(x,y)
monomials=[1,x,y,x*x,x*y,y*y]
def flat(m):return list(m)
def canon(v):return str(v)
def rows(obj):return ["".join([])+",".join(map(canon,v if isinstance(v,(list,tuple)) else [v])) for v in obj.values()]
def co(q): return [Poly(q,x,y).coeff_monomial(m) for m in monomials]
def one(a):return Matrix([sum(a[i]*monomials[i] for i in range(3)),sum(a[3+i]*monomials[i] for i in range(3))])
def ref_geom(j,b,p,v,c):
    J=Matrix(2,2,j); B=Matrix(b);P=Matrix(p);V=Matrix(v);C=Matrix(c);d=J.det()
    G=J.T*J; vv=J*V; cc=J.T*C
    assert (C.T*vv)[0]==(cc.T*V)[0]
    assert (vv.T*vv)[0]==(V.T*G*V)[0]
    assert G.det()==d*d
    assert J.inv()*(J*P+B-B)==P
    return dict(determinant=d,orientation=s.sign(d),image=flat(J*P+B),inverse=flat(J.inv()),inverseOffset=flat(-J.inv()*B),pushforward=flat(vv),pullback=flat(cc),metric=flat(G),ambientPairing=(C.T*vv)[0],chartPairing=(cc.T*V)[0],ambientNormSquared=(vv.T*vv)[0],chartNormSquared=(V.T*G*V)[0],metricDeterminant=G.det())
def ref_transition(j,b,k,c):
    J=Matrix(2,2,j);K=Matrix(2,2,k);B=Matrix(b);C=Matrix(c)
    L=K.inv()*J;d=K.inv()*(B-C)
    assert K*L==J and K*d+C==B
    assert J.inv()*K*L==s.eye(2)
    return dict(linear=flat(L),offset=flat(d),determinant=L.det())
def ref_forms(j,b,a,c):
    J=Matrix(2,2,j);B=Matrix(b);d=J.det();X=J*Matrix(variables)+B;subs=dict(zip(variables,X))
    A=one(a);C=one(c);U=J.T*A.subs(subs,simultaneous=True);V=J.T*C.subs(subs,simultaneous=True)
    w=Matrix.hstack(A,C).det();w1=d*w.subs(subs,simultaneous=True);w2=Matrix.hstack(U,V).det()
    der=s.diff(A[1],x)-s.diff(A[0],y);der1=s.diff(U[1],x)-s.diff(U[0],y)
    assert s.expand(w1-w2)==0 and s.expand(der1-d*der)==0
    vs=[J*Matrix(z)+B for z in ([0,0],[1,0],[1,1],[0,1])]
    bd=0
    for i,z in enumerate(vs):
        delta=vs[(i+1)%4]-z;line=z+t*delta
        bd+=s.integrate(A.subs(dict(zip(variables,line)),simultaneous=True).dot(delta),(t,0,1))
    ar=s.integrate(s.integrate(der1,(x,0,1)),(y,0,1)); assert bd==ar
    return dict(wedge=co(w),firstPullback=co(U[0])[:3]+co(U[1])[:3],secondPullback=co(V[0])[:3]+co(V[1])[:3],pullbackWedge=co(w1),wedgeAfter=co(w2),derivative=der,derivativeAfter=der1,pullbackDerivative=d*der,boundaryIntegral=bd,areaIntegral=ar)
def cases():
    rng=random.Random(550056)
    vec=lambda n:[rng.randint(-16,16) for _ in range(n)]
    def chart():
        while True:
            j=vec(4)
            if Matrix(2,2,j).det():return j
    charts=[[1,0,0,1],[0,1,1,0],[16,15,15,14],[16,-16,16,16],[1,0,16,1],[0,-1,1,0]]
    for kind,backend,reference in [('G',affine_chart_geometry,ref_geom),('T',affine_chart_transition,ref_transition),('F',affine_exterior_forms,ref_forms)]:
        for i in range(50):
            j=charts[i] if i<len(charts) else chart()
            b=[16,-16] if i%7==0 else vec(2)
            if kind=='G': args=[j,b,vec(2),vec(2),vec(2)]
            elif kind=='T':args=[j,b,charts[-i-1] if i<len(charts) else chart(),vec(2)]
            else:
                a,c=(vec(6),vec(6)) if i>4 else ([0,0,0,0,1,0],[0,0,1,0,0,0])
                if i==4:c=a
                args=[j,b,a,c]
            expected=rows(reference(*args));actual=rows(backend(*args));assert actual==expected,(kind,args,actual,expected)
            yield '|'.join([kind]+[','.join(map(str,a)) for a in args]+expected)
if __name__=='__main__':
    data='\n'.join(cases())+'\n'
    path=Path(__file__).resolve().parents[1]/'tests/fixtures/affine-forms.txt'
    if '--write' in sys.argv:path.write_text(data)
    else:assert path.read_text()==data
    print('150 independent exact SymPy chart/transition/forms fixtures')
