module LegendreSpherical
export legendre_coefficients,legendre_jet,associated_legendre,spherical_harmonic,gauss_legendre
const MAX=16
const PI=Float64(pi)
const POLE_SINE=2.0^-60
function integer(x,a,b)
    x isa Integer&&!(x isa Bool)&&a<=x<=b||throw(ArgumentError("bounded integer"));Int(x)
end
order(l)=integer(l,0,MAX)
degree(l,m)=integer(m,-l,l)
function bounded(x,a,b)
    x isa Real&&!(x isa Bool)&&isfinite(x)&&a<=x<=b||throw(ArgumentError("bounded finite real"))
    y=Float64(x);isfinite(y)&&a<=y<=b&&!(x!=0&&y==0)||throw(ArgumentError("bounded finite real"));y
end
function legendre_coefficients(l)
    l=order(l);c=zeros(BigInt,l+1)
    for k in 0:l÷2;c[l-2k+1]=(-1)^k*binomial(big(l),k)*binomial(big(2l-2k),l);end
    (numerators=string.(c),denominator=string(big(1)<<l))
end
function jets(l,x)
    l==0&&return (1.,0.,0.)
    a=(1.,0.,0.);b=(x,1.,0.)
    for k in 1:l-1
        c=(((2k+1)*x*b[1]-k*a[1])/(k+1),((2k+1)*(b[1]+x*b[2])-k*a[2])/(k+1),((2k+1)*(2b[2]+x*b[3])-k*a[3])/(k+1));a,b=b,c
    end
    b
end
function legendre_jet(l,x)
    l=order(l);x=bounded(x,-1.,1.);p,d,dd=jets(l,x);(value=p,derivative=d,secondDerivative=dd)
end
function assoc(l,m,c,s)
    p=1.;dp=0.
    for k in 1:m;p,dp=-(2k-1)*s*p,-(2k-1)*(c*p+s*dp);end
    l==m&&return (p,dp)
    a,da=p,dp;b=(2m+1)*c*p;db=(2m+1)*(-s*p+c*dp)
    for k in m+1:l-1
        q=((2k+1)*c*b-(k+m)*a)/(k-m+1);dq=((2k+1)*(-s*b+c*db)-(k+m)*da)/(k-m+1);a,da,b,db=b,db,q,dq
    end
    b,db
end
function ratio(l,m)
    r=1.;for k in l-m+1:l+m;r/=k;end;r
end
function associated_legendre(l,m,x)
    l=order(l);m=degree(l,m);x=bounded(x,-1.,1.);k=abs(m);p,d=assoc(l,k,x,sqrt((1-x)*(1+x)))
    f=m<0 ? (isodd(k) ? -1 : 1)*ratio(l,k) : 1.
    (value=f*p,polarDerivative=f*d)
end
function phase(k,phi)
    for j in -4:4
        phi==j*PI/2&&return ((1.,0.),(0.,1.),(-1.,0.),(0.,-1.))[mod(k*j,4)+1]
    end
    cos(k*phi),sin(k*phi)
end
function spherical_harmonic(l,m,theta,phi)
    l=order(l);m=degree(l,m);theta=bounded(theta,0.,PI);phi=bounded(phi,-2PI,2PI)
    k=abs(m);pole=theta==0||theta==PI;c=theta==0 ? 1. : theta==PI ? -1. : cos(theta);s=pole ? 0. : sin(theta)
    k>0&&!pole&&s<POLE_SINE&&throw(ArgumentError("nonzero polar sine below supported range"))
    p,d=assoc(l,k,c,s);normalization=sqrt(((2l+1)/(4PI))*ratio(l,k));sign=m<0&&isodd(k) ? -1 : 1
    a=sign*normalization*p;da=sign*normalization*d;u,v=phase(m,phi);z=[a*u,a*v];power=a*a
    (value=z,thetaDerivative=[da*u,da*v],phiDerivative=[-m*z[2],m*z[1]],amplitude=a,normalization=normalization,absSquared=power==0&&a!=0 ? nothing : power,logAbsSquared=a==0 ? nothing : 2log(abs(a)))
end
function roots(n)
    prev=Float64[]
    for k in 1:n
        edges=vcat(-1.,prev,1.);r=Float64[]
        for j in 1:k
            a,b=edges[j],edges[j+1];fa=jets(k,a)[1];fb=jets(k,b)[1];fa*fb<0||error("interlacing bracket unresolved")
            for _ in 1:80
                c=a+(b-a)/2;(c==a||c==b)&&break;f=jets(k,c)[1]
                if f==0;a=b=c;fa=fb=0.;break;end
                if (f<0)==(fa<0);a=c;fa=f;else;b=c;fb=f;end
            end
            push!(r,abs(fa)<=abs(fb) ? a : b)
        end
        for j in 1:k÷2;r[j]=-r[k+1-j];end
        isodd(k)&&(r[(k+1)÷2]=0.);prev=r
    end
    prev
end
function gauss_legendre(n)
    n=order(n);n>0||throw(ArgumentError("quadrature order 1..16"));nodes=roots(n)
    weights=[begin d=jets(n,x)[2];2/((1-x)*(1+x)*d*d) end for x in nodes]
    root=maximum(abs(jets(n,x)[1]) for x in nodes);moments=[sum(w*x^k for (x,w) in zip(nodes,weights)) for k in 0:2n-1]
    moment=maximum(abs(v-(isodd(k-1) ? 0. : 2/k)) for (k,v) in enumerate(moments))
    all(x->-1<x<1,nodes)&&issorted(nodes)&&all(>(0),diff(nodes))&&all(>(0),weights)&&root<=2e-13&&moment<=2e-12||error("quadrature numerical certificate unresolved")
    (nodes=nodes,weights=weights,theoreticalDegree=2n-1,rootResidualMax=root,momentResidualMax=moment,weightSum=moments[1],certificateValid=true)
end
end
