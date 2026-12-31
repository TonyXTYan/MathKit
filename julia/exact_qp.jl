module ExactQP
include("exact_linear.jl")
using .ExactLinear
export box_quadratic_program,simplex_quadratic_program,box_quadratic_certificate,simplex_quadratic_certificate
const Q=Rational{BigInt}
integer(x,a,b)=x isa Integer&&!(x isa Bool)&&a<=x<=b ? Int(x) : throw(ArgumentError("bounded integer"))
function vect(x,n,a,b)
    x isa AbstractVector&&length(x)==n||throw(ArgumentError("vector shape"));integer.(x,a,b)
end
function problem(A,b)
    A isa AbstractMatrix&&size(A,1)==size(A,2)||throw(ArgumentError("matrix shape"))
    n=integer(size(A,1),1,5);M=integer.(A,-16,16);B=vect(b,n,-64,64)
    M==transpose(M)||throw(ArgumentError("symmetric matrix required"))
    margin=minimum(M[i,i]-sum((abs(M[i,j]) for j in 1:n if i!=j);init=0) for i in 1:n)
    margin>0||throw(ArgumentError("strict positive Gershgorin margin required"))
    (n,M,B,margin)
end
function bounds(p,l,h)
    n=p[1];lo=vect(l,n,-8,8);hi=vect(h,n,-8,8);(lo,hi,findfirst(i->lo[i]>hi[i],1:n))
end
strq(z)=denominator(z)==1 ? string(numerator(z)) : string(numerator(z),"/",denominator(z))
function parseq(s)
    s isa AbstractString&&length(s)<=36&&occursin(r"^-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?$",s)||throw(ArgumentError("canonical rational string"))
    r=split(s,"/");a=parse(BigInt,r[1]);b=length(r)==1 ? big(1) : parse(BigInt,r[2])
    abs(a)<=big(10)^13&&b<=big(10)^9||throw(ArgumentError("rational capacity"));z=a//b
    strq(z)==s||throw(ArgumentError("canonical rational string"));z
end
function capacity(v)
    foldl(lcm,denominator.(v);init=big(1))<=big(10)^9||throw(ArgumentError("common rational denominator capacity"))
end
function candidate(x,n)
    x isa AbstractVector&&length(x)==n||throw(ArgumentError("candidate shape"));v=parseq.(x)
    all(z->abs(z)<=64,v)||throw(ArgumentError("candidate magnitude capacity"));capacity(v);v
end
function unique(A,b)
    v=exact_linear_system(A,b);v.rank==size(A,1)&&isempty(v.kernel)&&v.particular!==nothing||error("unique KKT system expected")
    parseq.(v.particular)
end
gradient(p,x)=p[2]*x+p[3]
function energies(p,x,g)
    lin=sum(p[3].*x);quad=sum(x.*(g-p[3]))/2
    (objective=strq(quad+lin),quadraticEnergy=strq(quad),linearEnergy=strq(lin))
end
function boxcheck(p,l,h,x)
    n,A,B,margin=p;g=gradient(p,x);feasible=all(l.<=x.<=h);atL=x.==l;atU=x.==h
    L=[atL[i]&&g[i]>0 ? g[i] : Q(0) for i in 1:n];U=[atU[i]&&g[i]<0 ? -g[i] : Q(0) for i in 1:n]
    stationary=all(iszero,g-L+U)&&all(iszero,L.*(x-l))&&all(iszero,U.*(h-x))
    state=[atL[i]&&atU[i] ? "fixed" : atL[i] ? "lower" : atU[i] ? "upper" : "free" for i in 1:n]
    merge((certificateValid=feasible&&stationary,feasible=feasible,stationary=stationary,convexityMargin=margin,x=strq.(x),gradient=strq.(g),lowerMultipliers=strq.(L),upperMultipliers=strq.(U),activeState=state),energies(p,x,g))
end
function simplexcheck(p,mass,x,lambda=nothing)
    n,A,B,margin=p;g=gradient(p,x);feasible=mass>=0&&all(>=(0),x)&&sum(x)==mass
    if lambda===nothing
        k=findfirst(>(0),x);lambda=k===nothing ? -minimum(g) : -g[k]
    end
    mu=g.+lambda;stationary=all(>=(0),mu)&&all(iszero,mu.*x)
    state=[v==0 ? "zero" : v>0 ? "positive" : "negative" for v in x]
    merge((certificateValid=feasible&&stationary,feasible=feasible,stationary=stationary,convexityMargin=margin,x=strq.(x),gradient=strq.(g),lambda=strq(lambda),nonnegativeMultipliers=strq.(mu),activeState=state),energies(p,x,g))
end
function box_quadratic_certificate(A,b,l,h,x)
    p=problem(A,b);lo,hi,_=bounds(p,l,h);boxcheck(p,lo,hi,candidate(x,p[1]))
end
function simplex_quadratic_certificate(A,b,mass,x,lambda=nothing)
    p=problem(A,b);m=integer(mass,-16,16);v=candidate(x,p[1]);z=lambda===nothing ? nothing : parseq(lambda)
    if z!==nothing
        abs(z)<=10000||throw(ArgumentError("lambda magnitude capacity"));capacity(vcat(v,z))
    end
    simplexcheck(p,m,v,z)
end
function box_quadratic_program(Q0,b,l,h)
    p=problem(Q0,b);n,A,B,margin=p;lo,hi,bad=bounds(p,l,h)
    bad!==nothing&&return (status="infeasible",reason="lower exceeds upper",index=bad-1,convexityMargin=margin,certificateValid=true)
    movable=findall(lo.<hi);solves=0
    for code in 0:3^length(movable)-1
        word=code;state=fill("fixed",n);fixed=copy(lo);free=Int[]
        for i in movable
            digit=word%3;word÷=3;state[i]=("free","lower","upper")[digit+1]
            digit==0&&push!(free,i);digit==2&&(fixed[i]=hi[i])
        end
        x=Q.(fixed)
        if !isempty(free)
            rhs=[-B[i]-sum((A[i,j]*fixed[j] for j in 1:n if state[j]!="free");init=0) for i in free]
            x[free]=unique(A[free,free],rhs);solves+=1
        end
        c=boxcheck(p,lo,hi,x)
        c.certificateValid&&return merge((status="optimal",patternsChecked=code+1,systemsSolved=solves,searchPattern=state),c)
    end
    error("no KKT candidate")
end
function simplex_quadratic_program(Q0,b,mass)
    p=problem(Q0,b);n,A,B,margin=p;mass=integer(mass,-16,16)
    mass<0&&return (status="infeasible",reason="negative simplex mass",convexityMargin=margin,certificateValid=true)
    if mass==0
        c=simplexcheck(p,mass,zeros(Q,n));c.certificateValid||error("zero mass certificate")
        return merge((status="optimal",patternsChecked=1,systemsSolved=0,searchSupport=Int[]),c)
    end
    for mask in 1:2^n-1
        free=[i for i in 1:n if (mask&(1<<(i-1)))!=0];m=length(free)
        a=vcat(hcat(A[free,free],ones(Int,m)),hcat(ones(Int,1,m),zeros(Int,1,1)))
        v=unique(a,vcat(-B[free],mass));x=zeros(Q,n);x[free]=v[1:m]
        c=simplexcheck(p,mass,x,v[end]);c.certificateValid&&return merge((status="optimal",patternsChecked=mask,systemsSolved=mask,searchSupport=free.-1),c)
    end
    error("no KKT candidate")
end
end
