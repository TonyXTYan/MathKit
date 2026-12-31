module ReducibleMarkov
include("exact_linear.jl")
using .ExactLinear
export reducible_markov, absorbing_walk, exact_markov_prefix
const Q=Rational{BigInt}
integer(x,a,b)=x isa Integer && !(x isa Bool) && a<=x<=b ? Int(x) : throw(ArgumentError("bounded integer"))
function readw(weights,initial)
    weights isa AbstractMatrix && size(weights,1)==size(weights,2)||throw(ArgumentError("square matrix"))
    n=integer(size(weights,1),1,6); W=integer.(weights,0,16); s=vec(sum(W,dims=2))
    all(>(0),s)||throw(ArgumentError("zero row"))
    initial===nothing&&(initial=ones(Int,n))
    initial isa AbstractVector&&length(initial)==n||throw(ArgumentError("initial shape"))
    m=integer.(initial,0,16); ms=sum(m); ms>0||throw(ArgumentError("zero initial"))
    n,W,s,ms,Q.(m)./ms,Q.(W)./s
end
strq(q)=denominator(q)==1 ? string(numerator(q)) : string(numerator(q),"/",denominator(q))
parseq(x)=begin p=split(x,"/");parse(BigInt,p[1])//(length(p)==1 ? big(1) : parse(BigInt,p[2])) end
rows(x)=[strq.(collect(r)) for r in eachrow(x)]
function unique(a,b)
    v=exact_linear_system(a,b)
    v.rank==size(a,1)&&isempty(v.kernel)&&v.particular!==nothing||error("nonunique")
    parseq.(v.particular)
end
stationary(P,v)=all(>=(0),v)&&sum(v)==1&&P' * v==v
function reducible_markov(weights,initial=nothing)
    n,W,s,ms,mu,P=readw(weights,initial)
    reach=[i==j||W[i,j]>0 for i in 1:n,j in 1:n]
    for k in 1:n,i in 1:n,j in 1:n; reach[i,j]|=reach[i,k]&&reach[k,j];end
    paths=Matrix{Union{Nothing,Vector{Int}}}(nothing,n,n)
    for i in 1:n
        q=[i]; paths[i,i]=[i-1]; k=1
        while k<=length(q)
            u=q[k];k+=1
            for v in 1:n
                if W[u,v]>0&&paths[i,v]===nothing
                    paths[i,v]=vcat(paths[i,u],v-1);push!(q,v)
                end
            end
        end
        all(j->reach[i,j]==(paths[i,j]!==nothing),1:n)||error("reach certificate")
    end
    classes=[]; ci=Int[]; tr=Int[]; seen=falses(n)
    for i in 1:n
        seen[i]&&continue
        st=[j for j in 1:n if reach[i,j]&&reach[j,i]]; seen[st].=true
        closed=all(W[u,v]==0||v in st for u in st,v in 1:n);period=nothing
        if closed
            g=0
            for u in st,v in st
                W[u,v]>0&&(g=gcd(g,length(paths[i,u])+1-length(paths[i,v])))
            end
            g>0||error("period certificate");period=g;push!(ci,length(classes)+1)
        else
            append!(tr,st)
        end
        push!(classes,(states=st,closed=closed,period=period))
    end
    sort!(tr); c=length(ci); count=0; basis=zeros(Q,n,c);H=zeros(Q,n,c);t=zeros(Q,n)
    for (j,idx) in enumerate(ci)
        st=classes[idx].states;m=length(st)
        A=[r==m ? s[v] : W[v,st[r]]-(v==st[r] ? s[v] : 0) for r in 1:m,v in st]
        b=[Int(r==m) for r in 1:m];v=unique(A,b);count+=1;basis[st,j]=s[st].*v
        stationary(P,basis[:,j])&&all(>(0),basis[st,j])||error("stationary certificate")
        H[st,j].=1
    end
    if !isempty(tr)
        A=[(i==j ? s[i] : 0)-W[i,j] for i in tr,j in tr]
        for (j,idx) in enumerate(ci)
            H[tr,j]=unique(A,[sum(W[i,v] for v in classes[idx].states) for i in tr]);count+=1
        end
        t[tr]=unique(A,s[tr]);count+=1
    end
    all(>=(0),H)&&all(==(1),sum(H,dims=2))&&P*H==H||error("absorption certificate")
    all((H[i,j]>0)==reach[i,classes[idx].states[1]] for i in 1:n for (j,idx) in enumerate(ci))||error("absorption reachability")
    all(>=(0),t)&&all(t[i]==1+sum(P[i,j]*t[j] for j in 1:n) for i in tr)||error("time certificate")
    alpha=H'*mu;mix=basis*alpha
    all(>=(0),alpha)&&sum(alpha)==1&&stationary(P,mix)||error("mixture certificate")
    (reachability=[collect(r) for r in eachrow(reach)],paths=[collect(r) for r in eachrow(paths)],
     classes=[(states=x.states.-1,closed=x.closed,period=x.period) for x in classes],closedClassIndices=ci.-1,transientStates=tr.-1,
     transition=rows(P),initialDistribution=strq.(mu),stationaryBasis=rows(basis'),absorption=rows(H),expectedStepsToClosed=strq.(t),
     classWeights=strq.(alpha),stationaryMixture=strq.(mix),pointwiseConvergenceGuaranteed=all(alpha[j]==0||classes[idx].period==1 for (j,idx) in enumerate(ci)),
     solveCount=count,certificateValid=true)
end
function absorbing_walk(states,left,right,start)
    n=integer(states,2,6); l=integer(left,1,16);r=integer(right,1,16);a=integer(start,0,n-1)
    W=zeros(Int,n,n);W[1,1]=W[n,n]=1
    for i in 2:n-1;W[i,i-1]=l;W[i,i+1]=r;end
    reducible_markov(W,[Int(i==a+1) for i in 1:n])
end
function exact_markov_prefix(weights,initial,steps)
    n,W,s,ms,mu,P=readw(weights,initial); k=integer(steps,1,8);L=foldl(lcm,big.(s);init=big(1))
    ms*L^k*k<=big(2)^110||throw(ArgumentError("exact prefix rational capacity"))
    d=[mu]
    for _ in 1:k
        u=P'*d[end];all(>=(0),u)&&sum(u)==1||error("prefix mass");push!(d,u)
    end
    meanq(r)=strq.(reduce(+,r)./k)
    (distributions=[strq.(v) for v in d],cesaroAverage=meanq(d[1:k]),postStepAverage=meanq(d[2:k+1]),steps=k,commonRowDenominator=string(L),certificateValid=true)
end
end
