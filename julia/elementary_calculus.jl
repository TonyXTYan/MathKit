module ElementaryCalculusBackend
export elementary_integral,affine_washer_volume,power_improper_integral,elementary_taylor,alternating_harmonic,flat_taylor_counterexample,geometric_series
const MIN=floatmin(Float64);const EPS=eps(Float64)
function real(x,lo,hi)
    x isa Real&&!(x isa Bool)&&isfinite(x)&&lo<=x<=hi||throw(ArgumentError("bounded real"))
    z=Float64(x)
    x!=0&&z==0&&throw(ArgumentError("conversion under-resolved"))
    z==0 ? 0.0 : z
end
function countint(n,lo,hi)
    n isa Integer&&!(n isa Bool)&&lo<=n<=hi||throw(ArgumentError("bounded integer"))
    Int(n)
end
kind(f)=f in ("sin","cos","exp") ? f : throw(ArgumentError("elementary function"))
function sum2(a,b)
    s=a+b;z=s-a;s,(a-(s-z))+(b-z)
end
function acc(values)
    s=c=0.0
    for v in values
        s,e=sum2(s,v);c+=e
    end
    s+c
end
function normal(x)
    x!=0&&abs(x)<MIN&&throw(ArgumentError("subnormal result unresolved"))
    x==0 ? 0.0 : x
end
# avoid name shadowing in logbound
logbound(l::Float64)=l<Base.log(MIN) ? nothing : exp(l)
logbound(::Nothing)=0.0
function elementary_integral(f,a,b)
    f=kind(f);a=real(a,-40,40);b=real(b,-40,40)
    a==b&&return (value=0.0,relativeResolved=true)
    sign=a<b ? 1.0 : -1.0
    if sign<0;a,b=b,a;end
    w,we=sum2(b,-a);mid2,me=sum2(a,b);m,e,h,he=mid2/2,me/2,w/2,we/2
    w<MIN&&throw(ArgumentError("interval width unresolved"))
    half=h+he;si=half==0 ? 1.0 : (sin(h)*cos(he)+cos(h)*sin(he))/half;sh=half==0 ? 1.0 : (sinh(h)*cosh(he)+cosh(h)*sinh(he))/half
    sm=sin(m)*cos(e)+cos(m)*sin(e);cm=cos(m)*cos(e)-sin(m)*sin(e)
    center=f=="sin" ? sm : f=="cos" ? cm : exp(m)*exp(e);factor=f=="exp" ? sh : si
    v=sign*((w*center)*factor+we*center*factor);structural=f=="sin"&&a==-b
    resolved=structural||f=="exp"||(abs(center)>64*EPS/1e-6&&abs(factor)>64*EPS/1e-6)
    v==0&&!structural&&resolved&&throw(ArgumentError("nonzero integral under-resolved"))
    (value=normal(v),relativeResolved=resolved)
end
function affine_washer_volume(length,outer,inner)
    l=real(length,0,1e90)
    pair(x)=x isa AbstractVector&&Base.length(x)==2 ? [real(v,0,1e90) for v in x] : throw(ArgumentError("radius endpoints"))
    R=pair(outer);r=pair(inner)
    any(R.<r)&&throw(ArgumentError("crossed radii"))
    any(x->x!=0&&x<1e-90,[l;R;r])&&throw(ArgumentError("scale unresolved"))
    d=R-r;s=R+r;mean=(d[1]*s[1]+(d[1]*s[2]+d[2]*s[1])/2+d[2]*s[2])/3
    (quadraticMean=mean,volume=pi*(l*mean))
end
function power_improper_integral(p,R)
    p=real(p,-16,16);R=real(R,1,1e12);d=1-p;l=log(R)
    converges=p>1
    (partial=d==0 ? l : expm1(d*l)/d,converges=converges,total=converges ? 1/(p-1) : nothing,tail=converges ? exp(d*l)/(p-1) : nothing)
end
function elementary_taylor(f,x,n)
    f=kind(f);x=real(x,-8,8);n=countint(n,0,64)
    x!=0&&abs(x)<1e-140&&throw(ArgumentError("argument scale unresolved"))
    t=1.0;lf=0.0;terms=Float64[]
    for k in 0:n
        k>0&&(t*=x/k)
        push!(terms,f=="exp" ? t : f=="sin" ? (iseven(k) ? 0.0 : k%4==1 ? t : -t) : (isodd(k) ? 0.0 : k%4==0 ? t : -t))
        lf+=log(k+1)
    end
    value=acc(terms);mass=acc(abs.(terms));lr=x==0 ? nothing : (n+1)*log(abs(x))-lf+(f=="exp" ? max(0,x) : 0)
    (value=normal(value),reference=f=="sin" ? sin(x) : f=="cos" ? cos(x) : exp(x),degree=n,terms=terms,logRemainderBound=lr,remainderBound=logbound(lr),roundoffIndicator=64*EPS*mass,relativeResolved=abs(value)>64*EPS*mass/1e-6||mass==0)
end
function alternating_harmonic(n)
    n=countint(n,1,4096)
    (partial=acc((isodd(i) ? -1.0 : 1.0)/(i+1) for i in 0:n-1),limit=log(2.0),remainderBound=1/(n+1),remainderSign=isodd(n) ? -1 : 1)
end
function flat_taylor_counterexample(x)
    x=real(x,-2,2)
    x==0&&return (value=0.0,logValue=nothing,taylor=0,positive=false)
    abs(x)<1e-140&&throw(ArgumentError("argument scale unresolved"))
    z=1/x;l=-(z*z)
    (value=logbound(l),logValue=l,taylor=0,positive=true)
end
function geometric_series(r,n)
    r=real(r,-2,2);n=countint(n,1,128)
    r==0&&return (partial=1.0,converges=true,total=1.0,tail=0.0,logAbsTail=nothing)
    r==1&&return (partial=Float64(n),converges=false,total=nothing,tail=nothing,logAbsTail=nothing)
    a=n*log(abs(r));negative=r<0&&isodd(n);num=negative ? 1+exp(a) : -expm1(a);partial=num/(1-r)
    conv=abs(r)<1;lr=conv ? a-log1p(-r) : nothing;tail=conv ? logbound(lr) : nothing
    (partial=partial==0 ? 0.0 : partial,converges=conv,total=conv ? 1/(1-r) : nothing,tail=tail===nothing ? nothing : negative ? -tail : tail,logAbsTail=lr)
end
end
