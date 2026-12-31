module BesselJReference
export bessel_series_coefficients,bessel_j_jet,bessel_positive_zeros
const EPS=eps(Float64)
function bounded_int(n,a,b)
    n isa Integer && !(n isa Bool) && a<=n<=b || throw(ArgumentError("bounded integer"))
    Int(n)
end
function argument(x)
    x isa Real && !(x isa Bool) && isfinite(x) && -40<=x<=40 && (iszero(x)||abs(x)>=2.0^-50) || throw(ArgumentError("bounded argument"))
    y=Float64(x)
    isfinite(y) && abs(y)<=40 && (iszero(x)||abs(y)>=2.0^-50) || throw(ArgumentError("bounded stored argument"))
    y
end
sgn(k)=iseven(k) ? 1 : -1
logfact(n)=sum(log(i) for i in 2:n; init=0.)
function bessel_series_coefficients(n,terms)
    n=bounded_int(n,-16,16);terms=bounded_int(terms,1,12);k=abs(n);d=big(1);c=Tuple{BigInt,BigInt}[]
    for j in 0:terms-1
        j>0 && (d*=4*j*(k+j));push!(c,(big(sgn(j)),d))
    end
    (;order=n,leadingNumerator=big(n<0 ? sgn(k) : 1),leadingDenominator=big(2)^k*factorial(big(k)),coefficients=c)
end
mutable struct Acc
    s::Float64;c::Float64;m::Float64
end
Acc()=Acc(0.,0.,0.)
function add!(a,x)
    t=a.s+x;a.c+=abs(a.s)>=abs(x) ? (a.s-t)+x : (x-t)+a.s;a.s=t;a.m+=abs(x)
end
value(a)=a.s+a.c
function rule(n,x,N)
    a=[Acc() for _ in 1:3]
    for j in 0:N-1
        theta=2*pi*j/N;s=j==0||j==N÷2 ? 0. : j==N÷4 ? 1. : j==3*N÷4 ? -1. : sin(theta)
        p=n*theta-x*s;c=cos(p);u=sin(p)
        add!(a[1],c); add!(a[2],s*u);add!(a[3],-s*s*c)
    end
    ([value(v)/N for v in a],[v.m/N for v in a])
end
function bessel_j_jet(n,x)
    n=bounded_int(n,-16,16);x=argument(x);k=abs(n);s=n<0 ? sgn(k) : 1;a=abs(x)
    z,method,ind,logs,cmp,terms,samples=if x==0
        ([k==0 ? 1. : 0., k==1 ? .5 : 0., k==0 ? -.5 : k==2 ? .25 : 0.],"origin",zeros(3),nothing,nothing,0,0)
    elseif a<=max(6,k/2+4)
        lead=1.;for j in 1:k;lead*=a/(2*j);end
        fac=[lead,lead/a,lead/(a*a)];acc=[Acc() for _ in 1:3];t=1.
        for j in 0:96
            p=k+2*j;add!(acc[1],t);add!(acc[2],p*t);add!(acc[3],p*(p-1)*t)
            t*=-(a*a)/(4*(j+1)*(k+j+1))
        end
        p=k+194;lt=p*log(a/2)-logfact(97)-logfact(k+97);r=2*a*a/(4*98*(k+98));h=log1p(-r)
        (fac.*value.(acc),"series",64*EPS.*fac.*[v.m for v in acc],[lt-h,lt+log(p)-log(a)-h,lt+log(p*(p-1))-2*log(a)-h],nothing,97,0)
    else
        z,m=rule(k,a,256);b,_=rule(k,a,128);L=256-k-2
        la=log(2)+L*log(a/2)-logfact(L)+a*a/(4*(L+1))-log1p(-a/(2*(L+1)))
        (z,"periodic-quadrature",64*EPS*(1+k+a).*m,fill(la,3),abs.(z.-b),0,256)
    end
    for j in 1:3;z[j]*=s*(x<0 ? sgn(k)*(j==2 ? -1 : 1) : 1);end
    all(isfinite,z)||throw(ArgumentError("unresolved result"))
    (;value=z[1],derivative=z[2],secondDerivative=z[3],method,absoluteRoundoffIndicators=ind,analyticTailLogBounds=logs,comparison=cmp,relativeResolved=abs.(z).>100 .*ind,terms,samples)
end
function bessel_positive_zeros(n,count)
    n=bounded_int(n,-16,16);count=bounded_int(count,1,3);modes=NamedTuple[];prev=.25;last=bessel_j_jet(n,prev).value
    for i in 2:160
        length(modes)==count && break
        x=i/4;fx=bessel_j_jet(n,x).value;fx==0 && continue
        if last!=0 && (last<0)!=(fx<0)
            a,b,fa,fb=prev,x,last,fx;iterations=0;hit=nothing
            while iterations<80
                c=a+(b-a)/2;(c==a||c==b)&&break
                f=bessel_j_jet(n,c).value
                if f==0;hit=c;break;end
                if (f<0)==(fa<0);a,fa=c,f;else;b,fb=c,f;end
                iterations+=1
            end
            root=hit!==nothing ? hit : abs(fa)<=abs(fb) ? a : b;v=bessel_j_jet(n,root)
            fa*fb<0 && abs(v.value)<=2e-12 && 0<root<=40 ||throw(ArgumentError("unresolved root certificate"))
            push!(modes,(;root,value=v.value,derivative=v.derivative,scanBracket=[prev,x],scanValues=[last,fx],refinedBracket=[a,b],refinedValues=[fa,fb],iterations,radialNormAtRootEstimate=.5*v.derivative^2,certificateValid=true))
        end
        prev,last=x,fx
    end
    (;status=length(modes)==count ? "complete-scan" : "partial-scan",requested=count,scanStep=.25,scanLimit=40.,modes)
end
end
