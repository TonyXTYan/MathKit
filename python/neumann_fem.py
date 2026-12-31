"""Exact uniform P1 FE and piecewise-cubic reference on [0,1]."""
from fractions import Fraction
def _integer(x):
    if type(x) is not int or abs(x)>1000:raise ValueError("bounded integer")
    return x
def _vec(a,lo,hi):
    if not isinstance(a,(list,tuple)) or not lo<=len(a)<=hi:raise ValueError("bounded shape")
    return [_integer(x) for x in a]
def _rat(a,b=1):return str(Fraction(a,b))
def _mean(u):return u[0]+u[-1]+2*sum(u[1:-1])
def _res(s,b):return [(-s[0] if i==0 else s[-1] if i==len(s) else s[i-1]-s[i])-v for i,v in enumerate(b)]
def _check(b):
    if not b:raise ArithmeticError("internal FEM certificate failure")
def neumann_fem1d(force,mode,left,right,trial=None):
    f=_vec(force,2,33);n=len(f)-1;l,r=_integer(left),_integer(right)
    if mode not in ('NN','DN','ND'):raise ValueError("NN, DN, or ND mode required")
    ln,rn=mode[0]=='N',mode[1]=='N';nn=ln and rn
    t=None if trial is None else _vec(trial,n+1,n+1)
    if t is not None and ((not ln and t[0]!=l) or (not rn and t[n]!=r)):raise ValueError("trial violates Dirichlet value")
    bd=6*n;D=12*n**3;ed=72*n**4
    F=[0]*(n+1);element=[]
    for i in range(n):
        a,b=2*f[i]+f[i+1],f[i]+2*f[i+1];F[i]+=a;F[i+1]+=b;element.append([_rat(a,bd),_rat(b,bd)])
    Q=[0]*(n+1)
    if ln:Q[0]=bd*l
    if rn:Q[n]=bd*r
    B=[a+b for a,b in zip(F,Q)];comp=sum(B) if nn else None
    assembly=dict(mode=mode,elementLoads=element,stiffnessDiagonal=[str(n if i in (0,n) else 2*n) for i in range(n+1)],stiffnessOffDiagonal=[str(-n)]*n,
        sourceLoads=[_rat(x,bd) for x in F],boundaryLoads=[_rat(x,bd) for x in Q],loads=[_rat(x,bd) for x in B],sourceIntegral=_rat(sum(F),bd),compatibilityResidual=_rat(comp,bd) if nn else None,constantNullspace=nn)
    if nn and comp!=0:return {**assembly,"compatible":False,"solution":None}
    S=[0]*n;s=0
    if ln:
        for i in range(n):s-=B[i];S[i]=s
    else:
        for i in range(n-1,-1,-1):s+=B[i+1];S[i]=s
    W=[0]
    for s in S:W.append(W[-1]+s)
    offset=-_mean(W) if nn else D*l if not ln else D*r-2*n*W[n]
    U=[2*n*w+offset for w in W];R=_res(S,B)
    _check(all((not ln and i==0) or (not rn and i==n) or v==0 for i,v in enumerate(R)))
    _check(_mean(U)==0 if nn else U[0]==D*l if not ln else U[n]==D*r)
    strain=n*sum(x*x for x in S);work=sum(b*u for b,u in zip(B,U));energy=strain-work
    P=[s+2*f[i]+f[i+1] for i,s in enumerate(S)]+[S[-1]-f[-2]-2*f[-1]]
    _check(all(P[i]-3*(f[i]+f[i+1])==P[i+1] for i in range(n)))
    _check(not ln or P[0]==-bd*l);_check(not rn or P[n]==bd*r)
    err=sum(4*f[i]**2+7*f[i]*f[i+1]+4*f[i+1]**2 for i in range(n));delta=sum(f[i]+f[i+1] for i in range(n));_check(err>=0)
    cells=[[_rat(U[i],D),_rat(P[i],6*n*n),_rat(-f[i],2*n*n),_rat(f[i]-f[i+1],6*n*n)] for i in range(n)]
    T=None
    if t is not None:
        TS=[6*n*n*(t[i+1]-t[i]) for i in range(n)];TE=n*sum(x*x for x in TS)-D*sum(b*u for b,u in zip(B,t))
        variation=n*sum((x-y)**2 for x,y in zip(TS,S));_check(TE-energy==variation)
        T=dict(energy=_rat(TE,ed),energyGap=_rat(TE-energy,ed),variationEnergy=_rat(variation,ed),mean=_rat(_mean(t),2*n),weakResidual=[_rat(x,bd) for x in _res(TS,B)])
    return {**assembly,"compatible":True,"solution":dict(values=[_rat(x,D) for x in U],slopes=[_rat(x,bd) for x in S],weakResidual=[_rat(x,bd) for x in R],
        mean=_rat(_mean(U),2*n*D),strainEnergy=_rat(strain,ed),work=_rat(work,ed),energy=_rat(energy,ed),
        referenceCells=cells,referenceDerivatives=[_rat(x,bd) for x in P],referenceMean=_rat(_mean(U)+n*delta,2*n*D),meanZeroReferenceShift=_rat(-delta,24*n**3) if nn else None,
        derivativeErrorSquared=_rat(err,180*n**3),referenceEnergyPrediction=_rat(5*energy-n*err,360*n**4),trial=T)}
