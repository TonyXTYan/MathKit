module ConstantCurvatureGeodesics
export sphere_geodesic,hyperbolic_geodesic
const PI=Float64(pi)
function finite_real(x,lo,hi)
    (x isa Integer || x isa Union{Float16,Float32,Float64}) && !(x isa Bool) || throw(ArgumentError("bounded binary64 real"))
    lo<=x<=hi || throw(ArgumentError("bounded finite real"))
    y=Float64(x);isfinite(y) && lo<=y<=hi || throw(ArgumentError("bounded finite real"));y
end
function sc(x)
    x==0 && return (0.,1.)
    x==PI/2 && return (1.,0.)
    x==-PI/2 && return (-1.,0.)
    abs(x)==PI && return (0.,-1.)
    abs(x)==2PI && return (0.,1.)
    sincos(x)
end
add(a,x,b,y)=ntuple(i->a*x[i]+b*y[i],3)
function dotmetric(x,y,sign)
    s=0.;c=0.
    for v in (sign*x[1]*y[1],x[2]*y[2],x[3]*y[3])
        t=s+v;c+=abs(s)>=abs(v) ? (s-t)+v : (v-t)+s;s=t
    end
    s+c
end
function diagnostics(p,h,w,v,sign,cb,sb,indicator)
    d=(;positionNorm=abs(dotmetric(p,p,sign)-sign),tangentNorm=abs(dotmetric(h,h,sign)-1),transverseNorm=abs(dotmetric(w,w,sign)-1),positionTangent=abs(dotmetric(p,h,sign)),positionTransverse=abs(dotmetric(p,w,sign)),tangentTransverse=abs(dotmetric(h,w,sign)),transportedNorm=abs(dotmetric(v,v,sign)-1),positionTransported=abs(dotmetric(p,v,sign)),transportAlong=abs(dotmetric(v,h,sign)-cb),transportAcross=abs(dotmetric(v,w,sign)-sb))
    m=maximum(values(d));isfinite(m)&&m<=1e-8||throw(ArgumentError("embedding residual unresolved"))
    resolved(x)=map(a->abs(a)>1024indicator,x)
    (;residuals=d,maxResidual=m,errorIndicator=indicator,positionRelativeResolved=resolved(p),tangentRelativeResolved=resolved(h),transportRelativeResolved=resolved(v))
end
function args(R,lon,heading,beta,arc,maxarc)
    R=finite_real(R,1e-50,1e50);lon=finite_real(lon,-PI,PI);heading=finite_real(heading,-PI,PI);beta=finite_real(beta,-PI,PI);arc=finite_real(arc,-maxarc,maxarc)
    distance=R*arc;arc!=0 && abs(distance)<floatmin(Float64) && throw(ArgumentError("physical arc under-resolution"))
    (;R,lon,heading,beta,arc,distance)
end
function result(a,sgn,p0,h0,w,v0,p,h,v,sb,cb,scale)
    indicator=64eps(Float64)*(1+scale)*max(1,maximum(abs,p0),maximum(abs,h0),maximum(abs,w))*max(1,sgn==1 ? 1 : cosh(a.arc))
    (;radius=a.R,curvature=sgn/(a.R*a.R),signedArc=a.arc,signedDistance=a.distance,metric=sgn==1 ? "euclidean" : "lorentzian",startPosition=p0,startTangent=h0,startTransport=v0,position=p,tangent=h,transverse=w,transport=v,diagnostics(p,h,w,v,sgn,cb,sb,indicator)...)
end
function sphere_geodesic(R,latitude,longitude,heading,arc,beta)
    a=args(R,longitude,heading,beta,arc,2PI);lat=finite_real(latitude,-PI/2,PI/2)
    sl,cl=sc(lat);sp,cp=sc(a.lon);sh,ch=sc(a.heading);sa,ca=sc(a.arc);sb,cb=sc(a.beta)
    p0=(cl*cp,cl*sp,sl);north=(-sl*cp,-sl*sp,cl);east=(-sp,cp,0.)
    h0=add(ch,north,sh,east);w=add(-sh,north,ch,east);v0=add(cb,h0,sb,w)
    p=add(ca,p0,sa,h0);h=add(-sa,p0,ca,h0);v=add(cb,h,sb,w)
    result(a,1,p0,h0,w,v0,p,h,v,sb,cb,abs(lat)+abs(a.arc))
end
function hyperbolic_geodesic(R,rho,longitude,heading,arc,beta)
    a=args(R,longitude,heading,beta,arc,4);rho=finite_real(rho,0,4);scale=rho+abs(a.arc);scale<=5||throw(ArgumentError("combined rapidity cap"))
    sp,cp=sc(a.lon);sh,ch=sc(a.heading);sb,cb=sc(a.beta);sr,cr=sinh(rho),cosh(rho);sa,ca=sinh(a.arc),cosh(a.arc)
    p0=(cr,sr*cp,sr*sp);radial=(sr,cr*cp,cr*sp);east=(0.,-sp,cp)
    h0=add(ch,radial,sh,east);w=add(-sh,radial,ch,east);v0=add(cb,h0,sb,w)
    a.arc==0 && return result(a,-1,p0,h0,w,v0,p0,h0,v0,sb,cb,rho)
    forward=ch>=0 ? 1 : -1;delta=ch==0 ? 1. : forward==1 ? 2sin(a.heading/2)^2 : 2sin((PI-abs(a.heading))/2)^2
    u=rho+forward*a.arc;cs,ss=cosh(u),sinh(u);correction=forward*delta
    pt=cs-correction*sr*sa;pr=ss-correction*cr*sa;pe=sh*sa;ht=forward*ss-correction*sr*ca;hr=forward*cs-correction*cr*ca;he=sh*ca
    p=(pt,pr*cp-pe*sp,pr*sp+pe*cp);h=(ht,hr*cp-he*sp,hr*sp+he*cp);v=add(cb,h,sb,w)
    result(a,-1,p0,h0,w,v0,p,h,v,sb,cb,scale)
end
end
