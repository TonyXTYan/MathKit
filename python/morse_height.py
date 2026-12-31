"""Restricted analytic Morse heights, exact integer classification."""
from math import sqrt
LIM=10000
def _int(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def _vector(a):
    if not isinstance(a,(tuple,list)) or len(a)!=3:raise ValueError("three-coordinate direction required")
    return [_int(x,-LIM,LIM) for x in a]
def _point(id,p,h,signs,diag):
    index=sum(s<0 for s in signs)
    return {"id":id,"position":p,"height":h,"hessianSigns":signs,"hessianDiagonal":diag,"index":index,"localDegree":(-1)**index}
def _isolated(surface,points,levels,**extra):
    return dict(surface=surface,kind="isolated",morse=True,criticalPoints=points,criticalCircles=[],levels=levels,indexSignSum=sum(p["localDegree"] for p in points),**extra)
def _constant(surface):
    return dict(surface=surface,kind="constant",morse=False,criticalPoints=[],criticalCircles=[],levels=[],indexSignSum=None)
def sphere_height(direction):
    a,b,c=_vector(direction);S2=a*a+b*b+c*c
    if S2==0:return _constant("sphere")
    S=sqrt(S2);p=[a/S,b/S,c/S]
    return _isolated("sphere",[_point("min",[-x if x else 0 for x in p],-S,[1,1],[S,S]),_point("max",p,S,[-1,-1],[-S,-S])],[["min"],["max"]])
def torus_height(R,r,direction):
    R=_int(R,2,LIM);r=_int(r,1,R-1);a,b,c=_vector(direction);A2=a*a+b*b;S2=A2+c*c
    if S2==0:return _constant("torus")
    if A2==0:
        z=r*(1 if c>0 else -1);h=r*abs(c)
        return dict(surface="torus",kind="criticalCircles",morse=False,criticalPoints=[],criticalCircles=[
            dict(id="min-circle",center=[0,0,-z],radius=R,height=-h,transverseHessian=h,transverseIndex=0),
            dict(id="max-circle",center=[0,0,z],radius=R,height=h,transverseHessian=-h,transverseIndex=1)],levels=[["min-circle"],["max-circle"]],indexSignSum=None)
    A,S=sqrt(A2),sqrt(S2);AR=R*A;rS=r*S;diff=R*R*A2-r*r*S2;saddle=diff/(AR+rS)
    def make(side,alignment,id,height):
        cv=alignment*side*A/S;sv=alignment*c/S;rad=R+r*cv
        return _point(id,[side*rad*a/A,side*rad*b/A,r*sv],height,[-side,-alignment],[-side*A*rad,-alignment*rS])
    pts=[make(-1,-1,"min",-(AR+rS)),make(1,-1,"saddle-plus",saddle),make(-1,1,"saddle-minus",-saddle if saddle else 0),make(1,1,"max",AR+rS)]
    mid=[["saddle-plus","saddle-minus"]] if diff==0 else [["saddle-minus"],["saddle-plus"]] if diff>0 else [["saddle-plus"],["saddle-minus"]]
    return _isolated("torus",pts,[["min"],*mid,["max"]],saddleSquaredDifference=str(diff))
