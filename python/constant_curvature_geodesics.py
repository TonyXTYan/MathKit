"""Analytic bounded sphere and hyperboloid embedding paths."""
import math
EPS=2**-52
PI=math.pi
def _real(x,lo,hi):
    if type(x) not in (float,int) or not lo<=x<=hi:raise ValueError("bounded finite real")
    return float(x)
def _sc(x):
    if x==0:return 0.,1.
    if x==PI/2:return 1.,0.
    if x==-PI/2:return -1.,0.
    if abs(x)==PI:return 0.,-1.
    if abs(x)==2*PI:return 0.,1.
    return math.sin(x),math.cos(x)
def _add(a,x,b,y):return [a*v+b*y[i] for i,v in enumerate(x)]
def _dot(x,y,sign):
    s=c=0.
    for v in [sign*x[0]*y[0],x[1]*y[1],x[2]*y[2]]:
        t=s+v;c+=(s-t)+v if abs(s)>=abs(v) else (v-t)+s;s=t
    return s+c
def _diagnostics(p,h,w,v,sign,cb,sb,indicator):
    d=dict(positionNorm=abs(_dot(p,p,sign)-sign),tangentNorm=abs(_dot(h,h,sign)-1),transverseNorm=abs(_dot(w,w,sign)-1),positionTangent=abs(_dot(p,h,sign)),positionTransverse=abs(_dot(p,w,sign)),tangentTransverse=abs(_dot(h,w,sign)),transportedNorm=abs(_dot(v,v,sign)-1),positionTransported=abs(_dot(p,v,sign)),transportAlong=abs(_dot(v,h,sign)-cb),transportAcross=abs(_dot(v,w,sign)-sb))
    m=max(d.values())
    if not math.isfinite(m) or m>1e-8:raise ValueError("embedding residual unresolved")
    def resolved(x):return [abs(a)>1024*indicator for a in x]
    return dict(residuals=d,maxResidual=m,errorIndicator=indicator,positionRelativeResolved=resolved(p),tangentRelativeResolved=resolved(h),transportRelativeResolved=resolved(v))
def _args(R,lon,heading,beta,arc,maxarc):
    R=_real(R,1e-50,1e50);lon=_real(lon,-PI,PI);heading=_real(heading,-PI,PI);beta=_real(beta,-PI,PI);arc=_real(arc,-maxarc,maxarc)
    distance=R*arc
    if arc and abs(distance)<2**-1022:raise ValueError("physical arc under-resolution")
    return R,lon,heading,beta,arc,distance
def _result(a,sign,p0,h0,w,v0,p,h,v,sb,cb,scale):
    R,_,_,_,arc,dist=a
    indicator=64*EPS*(1+scale)*max(1,*map(abs,p0),*map(abs,h0),*map(abs,w))*max(1,1 if sign==1 else math.cosh(arc))
    return dict(radius=R,curvature=sign/(R*R),signedArc=arc,signedDistance=dist,metric="euclidean" if sign==1 else "lorentzian",startPosition=p0,startTangent=h0,startTransport=v0,position=p,tangent=h,transverse=w,transport=v,**_diagnostics(p,h,w,v,sign,cb,sb,indicator))
def sphere_geodesic(R,latitude,longitude,heading,arc,beta):
    a=_args(R,longitude,heading,beta,arc,2*PI);_,lon,hg,bt,arc,_=a;lat=_real(latitude,-PI/2,PI/2)
    sl,cl=_sc(lat);sp,cp=_sc(lon);sh,ch=_sc(hg);sa,ca=_sc(arc);sb,cb=_sc(bt)
    p0=[cl*cp,cl*sp,sl];north=[-sl*cp,-sl*sp,cl];east=[-sp,cp,0.]
    h0=_add(ch,north,sh,east);w=_add(-sh,north,ch,east);v0=_add(cb,h0,sb,w)
    p=_add(ca,p0,sa,h0);h=_add(-sa,p0,ca,h0);v=_add(cb,h,sb,w)
    return _result(a,1,p0,h0,w,v0,p,h,v,sb,cb,abs(lat)+abs(arc))
def hyperbolic_geodesic(R,rho,longitude,heading,arc,beta):
    a=_args(R,longitude,heading,beta,arc,4);_,lon,hg,bt,arc,_=a;rho=_real(rho,0,4)
    if rho+abs(arc)>5:raise ValueError("hyperbolic combined rapidity cap")
    sp,cp=_sc(lon);sh,ch=_sc(hg);sb,cb=_sc(bt)
    sr,cr=math.sinh(rho),math.cosh(rho);sa,ca=math.sinh(arc),math.cosh(arc)
    p0=[cr,sr*cp,sr*sp];radial=[sr,cr*cp,cr*sp];east=[0.,-sp,cp]
    h0=_add(ch,radial,sh,east);w=_add(-sh,radial,ch,east);v0=_add(cb,h0,sb,w)
    if arc==0:return _result(a,-1,p0,h0,w,v0,p0.copy(),h0.copy(),v0.copy(),sb,cb,rho)
    forward=1 if ch>=0 else -1
    delta=1 if ch==0 else 2*math.sin(hg/2)**2 if forward==1 else 2*math.sin((PI-abs(hg))/2)**2
    u=rho+forward*arc;cs,ss=math.cosh(u),math.sinh(u);correction=forward*delta
    pt=cs-correction*sr*sa;pr=ss-correction*cr*sa;pe=sh*sa
    ht=forward*ss-correction*sr*ca;hr=forward*cs-correction*cr*ca;he=sh*ca
    p=[pt,pr*cp-pe*sp,pr*sp+pe*cp];h=[ht,hr*cp-he*sp,hr*sp+he*cp];v=_add(cb,h,sb,w)
    return _result(a,-1,p0,h0,w,v0,p,h,v,sb,cb,rho+abs(arc))
