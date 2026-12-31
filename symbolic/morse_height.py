"""Independent 100-digit angle-based height/gradient/Hessian fixtures."""
from pathlib import Path
import math, random, sys
import mpmath as mp
import sympy as sp
mp.mp.dps=100
def symbolic_identities():
    R,r,A,B,u,v=sp.symbols("R r A B u v",real=True)
    h=A*(R+r*sp.cos(v))*sp.cos(u)+B*r*sp.sin(v)
    assert sp.simplify(sp.diff(h,u)+A*(R+r*sp.cos(v))*sp.sin(u))==0
    assert sp.simplify(sp.diff(h,v)-r*(-A*sp.sin(v)*sp.cos(u)+B*sp.cos(v)))==0
    assert sp.simplify(sp.diff(h,u,u)+A*(R+r*sp.cos(v))*sp.cos(u))==0
    assert sp.simplify(sp.diff(h,v,v)+r*(A*sp.cos(v)*sp.cos(u)+B*sp.sin(v)))==0
    assert sp.simplify(sp.diff(h,u,v)-A*r*sp.sin(v)*sp.sin(u))==0
    # sphere on orthonormal great-circle tangent: f(t)=f(0) cos t at an extremum.
    t,L=sp.symbols("t L",real=True)
    assert sp.diff(L*sp.cos(t),t,t).subs(t,0)==-L
def fmt(x):
    return mp.nstr(x,25,min_fixed=0,max_fixed=0) if x else '0'
def rowpoint(id,p,h,di):
    signs=[1 if z>0 else -1 for z in di];idx=signs.count(-1)
    return ','.join([id,str(idx),str((-1)**idx),*map(str,signs),*map(fmt,p),fmt(h),*map(fmt,di)])
def ref(surface,R,r,a,b,c):
    if not (a or b or c):return "constant|-|-|-|-"
    if surface=="sphere":
        S=mp.sqrt(a*a+b*b+c*c);ps=[]
        for sig,id in [(-1,"min"),(1,"max")]:
            p=[sig*mp.mpf(x)/S for x in (a,b,c)];ps.append(rowpoint(id,p,sig*S,[-sig*S,-sig*S]))
        return "isolated|2|-|min;max|"+";".join(ps)
    if not (a or b):
        h=r*abs(c);z=r*(1 if c>0 else -1)
        return f"criticalCircles|-|-|min-circle;max-circle|min-circle,{-z},{R},{-h},{h},0;max-circle,{z},{R},{h},{-h},1"
    A=mp.sqrt(a*a+b*b);phi=mp.atan2(b,a);diff=R*R*(a*a+b*b)-r*r*(a*a+b*b+c*c)
    pts=[]
    for sd,al,id in [(-1,-1,"min"),(1,-1,"saddle-plus"),(-1,1,"saddle-minus"),(1,1,"max")]:
        u=phi+(mp.pi if sd<0 else 0)
        v=mp.atan2(c,sd*A)+(mp.pi if al<0 else 0)
        p=[(R+r*mp.cos(v))*mp.cos(u),(R+r*mp.cos(v))*mp.sin(u),r*mp.sin(v)]
        if a==0:p[0]=mp.mpf(0)
        if b==0:p[1]=mp.mpf(0)
        if c==0:p[2]=mp.mpf(0)
        h=sum(x*y for x,y in zip((a,b,c),p))
        if diff==0 and sd!=al:h=mp.mpf(0)
        cos=mp.cos(u-phi);sin=mp.sin(u-phi)
        du=-A*(R+r*mp.cos(v))*sin
        dv=r*(-A*mp.sin(v)*cos+c*mp.cos(v))
        assert abs(du)<mp.mpf('1e-85') and abs(dv)<mp.mpf('1e-85')
        dim=[-A*(R+r*mp.cos(v))*cos,-r*(A*mp.cos(v)*cos+c*mp.sin(v))]
        pts.append(rowpoint(id,p,h,dim))
    mid="saddle-plus,saddle-minus" if diff==0 else "saddle-minus;saddle-plus" if diff>0 else "saddle-plus;saddle-minus"
    return f"isolated|0|{diff}|min;{mid};max|"+";".join(pts)
def fixture():
    rng=random.Random(190)
    dirs=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(0,0,-10000),(3,0,4),(-3,0,-4),(0,3,4),(10000,-10000,10000),(2911,0,5042),(1,0,10000)]
    cases=[("sphere",0,0,*a) for a in dirs]+[("torus",5,3,*a) for a in dirs]+[("torus",2,1,2911,0,5042),("torus",10000,9999,10000,0,0),("torus",10000,9999,10000,0,1),("torus",10000,6000,3000,0,4000)]
    for _ in range(90):
        a,b,c=[rng.randint(-10000,10000) for _ in range(3)]
        R=rng.randint(2,10000);r=rng.randint(1,R-1)
        cases.extend([("sphere",0,0,a,b,c),("torus",R,r,a,b,c)])
    return ''.join(','.join(map(str,row))+'\t'+ref(*row)+'\n' for row in cases)
if __name__=="__main__":
    symbolic_identities();p=Path(__file__).resolve().parents[1]/"tests/fixtures/morse-height.tsv";data=fixture()
    if "--write" in sys.argv:p.write_text(data)
    else:assert p.read_text()==data
    print(len(data.splitlines()),"100-digit height/gradient/Hessian fixtures; six symbolic derivatives")
