module DistributionHaar
export polynomial_delta_pair,polynomial_box_pair,polynomial_weak_jump,finite_haar_analyze,finite_haar_synthesize,finite_haar_energy,finite_haar_threshold
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("Integer outside reference domain"))
    Int(x)
end
function rational(a,b)
    g=gcd(a,b);[a÷g,b÷g]
end
function polynomial(c)
    c isa AbstractVector&&1<=length(c)<=7||throw(ArgumentError("Expected degree 0..6"))
    [big(integer(v,-1000,1000)) for v in c]
end
function point(a,d)
    d=integer(d,1,1024);big(integer(a,-4*d,4*d))
end
function derive(p,order)
    order=integer(order,0,6)
    for _ in 1:order
        p=[(i-1)*p[i] for i in 2:length(p)]
    end
    p
end
common(d)=420*big(d)^6
evalnum(p,a,d)=sum((420*v*a^(j-1)*big(d)^(7-j) for (j,v) in enumerate(p)),init=big(0))
function polynomial_delta_pair(c,a,den,order=0)
    den=integer(den,1,1024);order=integer(order,0,6)
    p=derive(polynomial(c),order);x=point(a,den)
    rational((-1)^order*evalnum(p,x,den),common(den))
end
function polynomial_box_pair(c,a,width,den,order=0)
    den=integer(den,1,1024);order=integer(order,0,6)
    p=derive(polynomial(c),order);x=point(a,den);h=big(integer(width,1,den));d=big(den)
    D=common(d);sign=(-1)^order;delta=sign*evalnum(p,x,d)
    total=big(0)
    for j in 0:length(p)-1,k in 0:2:j
        total+=p[j+1]*binomial(j,k)*x^(j-k)*h^k*d^(6-j)*(420÷(k+1))
    end
    total*=sign
    second=sum((abs(p[j+1])*j*(j-1)*big(5)^(j-2) for j in 2:length(p)-1),init=big(0))
    errorv=abs(total-delta);bn=h*h*second;bd=6*d*d
    errorv*bd<=bn*D||error("Internal mollification bound failure")
    (pair=rational(total,D),delta=rational(delta,D),error=rational(errorv,D),bound=rational(bn,bd))
end
function polynomial_weak_jump(c,lo,a,hi,den,left,right)
    den=integer(den,1,1024)
    p=polynomial(c);L,x,R=point(lo,den),point(a,den),point(hi,den)
    L<x<R||throw(ArgumentError("Expected ordered interval/jump"))
    l,r=integer(left,-1000,1000),integer(right,-1000,1000);D=common(den)
    jump=(r-l)*evalnum(p,x,den);boundary=l*evalnum(p,L,den)-r*evalnum(p,R,den)
    (negativeIntegral=rational(jump+boundary,D),jump=rational(jump,D),boundary=rational(boundary,D))
end
function haarlength(a)
    a isa AbstractVector&&1<=length(a)<=1024&&ispow2(length(a))||throw(ArgumentError("Expected power-of-two length 1..1024"))
    length(a)
end
function coefficients(a)
    n=haarlength(a);p=collect(a);integer(p[1],-n*1000000,n*1000000);k=1
    while k<n
        limit=n÷k*1000000
        for j in k+1:2*k
            integer(p[j],-limit,limit)
        end
        k*=2
    end
    Int.(p)
end
function finite_haar_analyze(values)
    haarlength(values);p=[integer(v,-1000000,1000000) for v in values];levels=Vector{Int}[]
    while length(p)>1
        push!(levels,[p[i]-p[i+1] for i in 1:2:length(p)])
        p=[p[i]+p[i+1] for i in 1:2:length(p)]
    end
    vcat(p,reverse(levels)...)
end
function finite_haar_synthesize(a)
    c=coefficients(a);n=length(c);p=[c[1]];k=1
    while k<n
        next=Int[]
        for i in 1:k
            d=k*c[k+i];push!(next,p[i]+d,p[i]-d)
        end
        p=next;k*=2
    end
    (scale=n,valuesScaled=p)
end
function finite_haar_energy(a)
    c=coefficients(a);n=length(c);energy=big(c[1])^2;k=1
    while k<n
        energy+=sum(k*big(c[j])^2 for j in k+1:2*k);k*=2
    end
    energy
end
function finite_haar_threshold(a,threshold)
    c=coefficients(a);n=length(c);t=big(integer(threshold,0,32000000));k=1;removed=0;removedEnergy=big(0)
    while k<n
        for j in k+1:2*k
            square=big(c[j])^2
            if square<t*t*(n÷k)
                if c[j]!=0
                    removed+=1;removedEnergy+=k*square
                end
                c[j]=0
            end
        end
        k*=2
    end
    (coefficients=c,removed=removed,removedEnergy=removedEnergy)
end
end
