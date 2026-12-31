module BesselYReference
include("bessel_j.jl")
using .BesselJReference: bessel_j_jet
export bessel_y_coefficients,bessel_y_jet
const GAMMA=0.57721566490153286060651209
const EPS=eps(Float64)
function bounded_int(n,a,b)
    n isa Integer && !(n isa Bool) && a<=n<=b || throw(ArgumentError("bounded integer"))
    Int(n)
end
function argument(x)
    x isa Real && !(x isa Bool) && isfinite(x) && 2.0^-30<=x<=8 || throw(ArgumentError("bounded positive argument"))
    y=Float64(x)
    2.0^-30<=y<=8 || throw(ArgumentError("bounded stored argument"))
    y
end
harmonic(n)=sum((big(1)//j for j in 1:n);init=big(0)//1)
frac(x)=(numerator(x),denominator(x))
function bessel_y_coefficients(n,terms)
    n=bounded_int(n,-16,16);terms=bounded_int(terms,1,12);k=abs(n)
    (;order=n,orderSign=n<0 && isodd(k) ? -1 : 1,singular=[(;power=2j-k,ratio=frac(factorial(big(k-j-1))//factorial(big(j)))) for j in 0:k-1],harmonicWeights=[frac(harmonic(j)+harmonic(k+j)) for j in 0:terms-1])
end
mutable struct Acc
    s::Float64;c::Float64;m::Float64
end
Acc()=Acc(0.,0.,0.)
function add!(a,v)
    t=a.s+v;a.c+=abs(a.s)>=abs(v) ? (a.s-t)+v : (v-t)+a.s;a.s=t;a.m+=abs(v)
end
val(a)=a.s+a.c
function contribution!(a,t,p,x)
    add!(a[1],t);add!(a[2],p*t/x);add!(a[3],p*(p-1)*t/(x*x))
end
function bessel_y_jet(n,x)
    n=bounded_int(n,-16,16);x=argument(x);k=abs(n);sgn=n<0&&isodd(k) ? -1 : 1
    a=[Acc() for _ in 1:3];t=1.
    if k>0
        for _ in 1:k;t*=2/x;end
        for j in 1:k-1;t*=j;end
        for j in 0:k-1
            contribution!(a,-t/pi,2j-k,x)
            j<k-1&&(t*=x*x/(4*(j+1)*(k-j-1)))
        end
    end
    t=1.;for j in 1:k;t*=x/(2j);end
    h0=0.;h1=sum(1/j for j in 1:k;init=0.)
    for j in 0:96
        contribution!(a,-(h0+h1-2GAMMA)*t/pi,k+2j,x)
        t*=-(x*x)/(4*(j+1)*(k+j+1));h0+=1/(j+1);h1+=1/(k+j+1)
    end
    J=bessel_j_jet(k,x);logx=log(x/2);c=2/pi
    add!(a[1],c*logx*J.value);add!(a[2],c*J.value/x);add!(a[2],c*logx*J.derivative)
    add!(a[3],2c*J.derivative/x);add!(a[3],-c*J.value/(x*x));add!(a[3],c*logx*J.secondDerivative)
    y=sgn.*val.(a);ji=J.absoluteRoundoffIndicators
    ind=128*EPS.*[v.m for v in a].+[abs(c*logx)*ji[1],c*ji[1]/x+abs(c*logx)*ji[2],2c*ji[2]/x+c*ji[1]/(x*x)+abs(c*logx)*ji[3]]
    all(isfinite,y)&&all(isfinite,ind)||throw(ArgumentError("unresolved Bessel Y"))
    jv,jd,jdd=sgn.*[J.value,J.derivative,J.secondDerivative]
    wr=x*(jv*y[2]-jd*y[1]);expected=2/pi;ode=Acc()
    for v in [x*x*y[3],x*y[2],(x*x-k*k)*y[1]];add!(ode,v);end
    rr=abs.(y).>100 .*ind
    (;value=y[1],derivative=y[2],secondDerivative=y[3],singularTerms=k,regularTerms=97,absoluteRoundoffIndicators=ind,relativeResolved=rr,
      relativeIndicators=[rr[j] ? ind[j]/abs(y[j]) : nothing for j in 1:3],jValue=jv,jDerivative=jd,jSecondDerivative=jdd,
      scaledWronskian=wr,expectedScaledWronskian=expected,wronskianResidual=wr-expected,normalizedOdeResidual=ode.m==0 ? nothing : val(ode)/ode.m)
end
end
