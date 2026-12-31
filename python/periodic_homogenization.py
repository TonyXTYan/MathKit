"""Exact bounded periodic layered scalar elliptic solution on [0,1]."""
from math import gcd,prod
def _int(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError("bounded integer")
    return x
def _q(a,b=1):
    g=gcd(a,b);return [str(a//g),str(b//g)]
def periodic_layered_homogenization(widths,conductivities,periods,left,right,forcing):
    if not isinstance(widths,(list,tuple)) or not 2<=len(widths)<=3 or not isinstance(conductivities,(list,tuple)) or len(conductivities)!=len(widths):raise ValueError("two or three matched phases")
    w=[_int(x,1,16) for x in widths];a=[_int(x,1,64) for x in conductivities];N=_int(periods,1,64);u0=_int(left,-1000,1000);u1=_int(right,-1000,1000);f=_int(forcing,-1000,1000);delta=u1-u0
    A=prod(a);v=[A//x for x in a];L=2*sum(w)*N;contrast=max(v)-min(v);s=r=m=0;raw=[(s,r,m)];segments=[]
    for j in range(N):
        for k in range(len(w)):
            start=s;index=len(raw)-1
            for _ in range(2):
                t=s+w[k];r+=v[k]*(t-s);m+=v[k]*(t*t-s*s);s=t;raw.append((s,r,m))
            segments.append((j,k,index,len(raw)-1,a[k]))
            if s-start!=2*w[k]:raise ArithmeticError("layer width certificate failed")
    R,M=r,m
    if s!=L or R<=0:raise ArithmeticError("resistance certificate failed")
    Qd=2*L*R;Qp=2*A*L*L*delta+f*M;Qep=2*delta*A*L+f*R;Ud=2*A*L*L*R;Ed=2*A*L*L*L;Hd=Ed*R
    Bd=Qd*A*N;Bp=(abs(Qp)+3*abs(f)*Qd)*contrast;flux_diff=Qp-L*Qep;flux_bound=2*abs(f)*contrast*L*L//N
    if abs(flux_diff)>flux_bound:raise ArithmeticError("flux homogenization certificate failed")
    maximum=0;samples=[]
    for s,r,m in raw:
        un=u0*Ud+Qp*r-f*m*R;en=(u0*L+delta*s)*2*A*L*L+f*s*(L-s)*R;error=un*L-en*R;flux=Qp-2*f*R*s;primitive=r*L-s*R;moment=m*L-s*s*R
        if abs(primitive)>contrast*L*L//N or abs(moment)>4*contrast*L*L*L//N or abs(error)>Bp*L*L//N:raise ArithmeticError("sample bound failure")
        maximum=max(maximum,abs(error))
        samples.append(dict(x=_q(s,L),value=_q(un,Ud),effectiveValue=_q(en,Ed),error=_q(error,Hd),flux=_q(flux,Qd),resistancePrimitive=_q(primitive,A*L*L)))
    if samples[0]['value']!=_q(u0) or samples[-1]['value']!=_q(u1):raise ArithmeticError("boundary certificate failed")
    out=[]
    for j,k,start,end,al in segments:
        sl,rl,ml=raw[start];sh,rh,mh=raw[end];ql=Qp-2*f*R*sl;qh=Qp-2*f*R*sh
        if qh-ql!=-2*f*R*(sh-sl) or rh-rl!=(A//al)*(sh-sl) or mh-ml!=(A//al)*(sh*sh-sl*sl):raise ArithmeticError("balance failure")
        out.append(dict(period=j,phase=k,start=start,end=end,conductivity=al,gradientStart=_q(ql,Qd*al),gradientEnd=_q(qh,Qd*al),fluxBalanceResidual=_q(0)))
    return dict(periods=N,phaseWidths=w,conductivities=a,forcing=f,effectiveConductivity=_q(A*L,R),totalResistance=_q(R,A*L),firstResistanceMoment=_q(M,2*A*L*L),reciprocalContrast=_q(contrast,A),
      initialFlux=_q(Qp,Qd),effectiveInitialFlux=_q(Qep,2*R),initialFluxDifference=_q(flux_diff,Qd),initialFluxDifferenceBound=_q(abs(f)*contrast*L,N*R),uniformErrorBound=_q(Bp,Bd),
      maxSampleError=_q(maximum,Hd),samples=samples,segments=out,certificateValid=True)
