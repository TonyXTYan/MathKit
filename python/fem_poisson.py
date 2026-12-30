"""Bounded exact linear finite elements using a common integer scale."""
from math import gcd, prod
def integer(x,limit):
    if type(x) is not int or abs(x)>limit:raise ValueError("bounded integer")
    return x
def vec(a,lo,hi,limit):
    if not isinstance(a,(list,tuple)) or not lo<=len(a)<=hi:raise ValueError("shape")
    return [integer(x,limit) for x in a]
def rat(a,b=1):
    g=gcd(a,b);a//=g;b//=g
    return str(a) if b==1 else f"{a}/{b}"
def residual(h,F,S,D,q):
    n=len(h)
    return [(-S[0] if i==0 else S[-1]-D*q if i==n else S[i-1]-S[i])-D//12*f for i,f in enumerate(F)]
def energy(h,F,S,U,D,q):
    return sum(v*s*s for v,s in zip(h,S))-D//6*sum(f*u for f,u in zip(F,U))-2*D*q*U[-1]
def poisson_fem_1d(mesh,force,left,right,kind="dirichlet",trial=None):
    x=vec(mesh,2,17,8);f=vec(force,3,3,8);l=integer(left,16);r=integer(right,16)
    if kind not in ("dirichlet","flux"):raise ValueError("right boundary kind")
    h=[b-a for a,b in zip(x,x[1:])]
    if any(v<=0 for v in h):raise ValueError("strictly increasing mesh")
    n=len(h);L=sum(h);F=[0]*(n+1);element_loads=[]
    for i,v in enumerate(h):
        a=f[0]+f[1]*x[i]+f[2]*x[i]**2;b=v*(f[1]+2*f[2]*x[i]);c=f[2]*v*v
        A=v*(6*a+2*b+c);B=v*(6*a+4*b+3*c)
        F[i]+=A;F[i+1]+=B;element_loads.append([rat(A,12),rat(B,12)])
    P=[0]
    for v in F[1:n]:P.append(P[-1]+v)
    direction=kind=="dirichlet";D=12*L if direction else 12;q=0 if direction else r
    S0=12*(r-l)+sum(v*p for v,p in zip(h,P)) if direction else F[n]+12*r+P[-1]
    S=[S0-(L if direction else 1)*p for p in P];U=[D*l]
    for v,s in zip(h,S):U.append(U[-1]+v*s)
    E=energy(h,F,S,U,D,q);R=residual(h,F,S,D,q);T=None
    if trial is not None:
        t=vec(trial,n+1,n+1,16)
        if t[0]!=l or (direction and t[n]!=r):raise ValueError("trial violates fixed boundary")
        H=prod(h);DT=D*H;UT=[v*DT for v in t];ST=[(UT[i+1]-UT[i])//v for i,v in enumerate(h)]
        ET=energy(h,F,ST,UT,DT,q);gap=ET-E*H*H;var=sum(v*(st-s*H)**2 for v,st,s in zip(h,ST,S))
        if gap!=var:raise ArithmeticError("energy certificate mismatch")
        T=dict(energy=rat(ET,2*DT*DT),gap=rat(gap,2*DT*DT),variationEnergy=rat(var,2*DT*DT),weakResidual=[rat(v,DT) for v in residual(h,F,ST,DT,q)])
    return dict(elementStiffness=[rat(1,v) for v in h],elementLoads=element_loads,
                stiffnessDiagonal=[rat(1,h[0])]+[rat(a+b,a*b) for a,b in zip(h,h[1:])]+[rat(1,h[-1])],
                stiffnessOffDiagonal=[rat(-1,v) for v in h],loads=[rat(v,12) for v in F],values=[rat(v,D) for v in U],slopes=[rat(v,D) for v in S],
                weakResidual=[rat(v,D) for v in R],energy=rat(E,2*D*D),trial=T)
