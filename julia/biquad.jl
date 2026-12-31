module BiquadFilters
include("signals.jl")
export biquad, biquad_response, cascade_response, filter_cascade, biquad_metrics, filtered_lock_in
const kinds=("lowpass","highpass","bandpass","notch")
function bound(x,l,h)
    x isa Real && !(x isa Bool) && l<=x<=h && isfinite(Float64(x)) || throw(ArgumentError("Bounded real required"))
    Float64(x)
end
function count(n,l,h)
    n isa Integer && !(n isa Bool) && l<=n<=h || throw(ArgumentError("Bounded integer required"))
    Int(n)
end
half(f)=(sin(pi*f),sin(pi*(.5-f)))
function pair(f)
    s,c=half(abs(f)); (2*c*c-1,sign(f)*2*s*c)
end
function biquad(kind,f0,q)
    kind in kinds || throw(ArgumentError("Unknown section"))
    f0=bound(f0,.005,.495); q=bound(q,.25,16); s,c=half(f0);cos0=2*c*c-1;alpha=s*c/q;d=1+alpha;a1=-2*cos0/d;a2=(1-alpha)/d
    b=kind=="lowpass" ? (s*s/d,2*s*s/d,s*s/d) : kind=="highpass" ? (c*c/d,-2*c*c/d,c*c/d) : kind=="bandpass" ? (alpha/d,0.,-alpha/d) : (1/d,a1,1/d)
    delta=a1*a1-4*a2; rho=delta<0 ? sqrt(a2) : (abs(a1)+sqrt(delta))/2
    0<=rho && rho+1e-12<1 || throw(ArgumentError("Unresolved pole stability"))
    rhoBound=max(rho,(abs(a1)+sqrt(max(0.,delta+64*eps(Float64))))/2)+1e-12
    rhoBound<1||throw(ArgumentError("Unresolved pole bound"))
    (;kind,f0,q,b,a1,a2,rho,rhoBound)
end
function section(s)
    (s isa AbstractVector || s isa Tuple) && length(s)==3 || throw(ArgumentError("Expected [kind,f0,Q]"))
    biquad(s...)
end
function sections(s)
    (s isa AbstractVector || s isa Tuple) || throw(ArgumentError("Expected section list"))
    count(length(s),1,8);map(section,s)
end
function run(x,c)
    b0,b1,b2=c.b;x1=x2=y1=y2=0.;out=Float64[]
    for v in x
        y=Signals.compensated_sum((b0*v,b1*x1,b2*x2,-c.a1*y1,-c.a2*y2))
        isfinite(y)&&abs(y)<=1e110 || throw(ArgumentError("Filter output outside range"))
        push!(out,y);x2,x1=x1,v;y2,y1=y1,y
    end
    out
end
function filter_cascade(x,s)
    x isa AbstractVector || throw(ArgumentError("Expected sample vector"))
    count(length(x),1,32768);v=bound.(x,-1e100,1e100)
    for c in sections(s);v=run(v,c);end;v
end
function biquad_response(kind,f0,q,f)
    c=biquad(kind,f0,q);f=bound(f,-.5,.5)
    f!=0 && abs(f)<1e-150 && throw(ArgumentError("Underresolved frequency"))
    u=abs(f);s,t=half(u);co,si=pair(f);s0,t0=half(c.f0);alpha=s0*t0/c.q
    diff=-2*sin(pi*(u+c.f0))*sin(pi*(u-c.f0));dr=2*diff;di=2*alpha*si;norm=dr*dr+di*di
    nr,ni=kind=="lowpass" ? (4*s0*s0*t*t,0.) : kind=="highpass" ? (-4*t0*t0*s*s,0.) : kind=="bandpass" ? (0.,2*alpha*si) : (2*diff,0.)
    re=(nr*dr+ni*di)/norm;im=(ni*dr-nr*di)/norm;magnitude=hypot(re,im);zero=nr==0&&ni==0
    (;re,im,magnitude,phase=zero ? nothing : atan(im,re),groupDelay=zero ? nothing : (dr*(2*alpha*co)-di*(-2*si))/norm)
end
function cascade_response(specs,f)
    re=1.;im=delay=0.;defined=true
    for c in sections(specs)
        r=biquad_response(c.kind,c.f0,c.q,f);re,im=re*r.re-im*r.im,re*r.im+im*r.re
        if isnothing(r.groupDelay);defined=false;else;delay+=r.groupDelay;end
    end
    magnitude=hypot(re,im);defined &= magnitude!=0
    (;re,im,magnitude,phase=defined ? atan(im,re) : nothing,groupDelay=defined ? delay : nothing)
end
function biquad_metrics(kind,f0,q,n=8192,tolerance=1e-6)
    c=biquad(kind,f0,q);n=count(n,3,32768);tolerance=bound(tolerance,1e-12,1)
    x=zeros(n+1);x[1]=1;h=run(x,c);energy=Signals.compensated_sum(v*v for v in h[1:n]);rho=c.rhoBound
    k=abs(h[n+1])+rho*abs(h[n]);r=rho*rho;l1=k/(1-rho)^2;l2=k*k*(1+r)/(1-r)^3
    (impulse=h[1:n],noiseGain=energy,noiseGainUpper=energy+l2,tailL1=l1,tailEnergy=l2,settled=l1<=tolerance,enbwUnitCycles=energy/2,enbwUnitCyclesUpper=(energy+l2)/2)
end
function filtered_lock_in(x,f,phase,s)
    cs=sections(s);f=bound(f,-.5,.5);f!=0&&abs(f)!=.5 || throw(ArgumentError("Quadrature calibration excludes DC/Nyquist"))
    all(c->c.kind=="lowpass",cs)||throw(ArgumentError("Lock-in requires unit-DC low-pass sections"))
    r=Signals.lock_in(x,f,phase,1);a=r.mixedX;b=r.mixedY
    for c in cs;a=run(a,c);b=run(b,c);end
    (mixedX=r.mixedX,mixedY=r.mixedY,coherent=r.coherent,filtered=[(x=u,y=v,amplitude=hypot(u,v),phase=u==v==0 ? nothing : atan(v,u)) for (u,v) in zip(a,b)])
end
end
