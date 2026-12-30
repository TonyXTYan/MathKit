module GaussianWick
export formal_wick_certificate,gaussian_chain_certificate
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function listing(x,lo,hi)
    (x isa AbstractVector || x isa Tuple) && lo<=length(x)<=hi || throw(ArgumentError("shape"))
    Any[v for v in x]
end
pairing_count(n)=isodd(n) ? 0 : prod(1:2:n-1;init=1)
function wick(cov,l)
    memo=Dict{Tuple,Tuple{Int64,Int64}}()
    function pair(a)
        isempty(a) && return (1,1)
        isodd(length(a)) && return (0,0)
        key=Tuple(a);haskey(memo,key) && return memo[key]
        w,c=0,0
        for j in 2:length(a)
            v,k=pair(vcat(a[2:j-1],a[j+1:end]));w+=cov[a[1]+1][a[j]+1]*v;c+=k
        end
        memo[key]=(w,c)
    end
    moment,count=pair(l);branches=Vector{Int64}[]
    if !isempty(l)&&iseven(length(l))
        for j in 2:length(l)
            v,c=pair(vcat(l[2:j-1],l[j+1:end]));w=cov[l[1]+1][l[j]+1]
            push!(branches,[j-1,w,v,c,w*v])
        end
    end
    count==pairing_count(length(l)) && (isempty(branches)||sum(b[5] for b in branches)==moment) || error("pairing certificate")
    (momentNumerator=moment,pairingCount=count,branches=branches)
end
function formal_wick_certificate(covariance,l)
    a=listing(covariance,1,8);n=length(a);cov=[[integer(x,-8,8) for x in listing(row,n,n)] for row in a]
    all(cov[i][j]==cov[j][i] for i in 1:n,j in 1:n)||throw(ArgumentError("symmetric matrix required"))
    wick(cov,[integer(x,0,n-1) for x in listing(l,0,10)])
end
function gaussian_chain_certificate(m,q,l)
    m=integer(m,0,4);q=[integer(x,-8,8) for x in listing(q,1,8)];n=length(q);a=2+m
    l=[integer(x,0,n-1) for x in listing(l,0,4)];theta=[1,a]
    for j in 2:n
        push!(theta,a*theta[j]-theta[j-1]);theta[j+1]>theta[j]||error("positive continuant")
    end
    det=theta[n+1];precision=[[i==j ? a : abs(i-j)==1 ? -1 : 0 for j in 1:n] for i in 1:n]
    inv=[[theta[min(i,j)]*theta[n+1-max(i,j)] for j in 1:n] for i in 1:n]
    for i in 1:n,j in 1:n
        a*inv[i][j]-(i>1 ? inv[i-1][j] : 0)-(i<n ? inv[i+1][j] : 0)==(i==j ? det : 0)||error("inverse certificate")
    end
    action=q[1]^2+q[end]^2+m*sum(x*x for x in q)+sum((q[i]-q[i-1])^2 for i in 2:n;init=0)
    quadratic=sum(q[i]*precision[i][j]*q[j] for i in 1:n,j in 1:n)
    action==quadratic && action>=0 || error("action certificate")
    w=wick(inv,l);d=isodd(length(l)) ? 1 : det^(length(l)÷2)
    (;continuants=theta,determinant=det,precision=precision,inverseNumerators=inv,twiceAction=action,normalizationSquared=[1,det],w...,momentDenominator=d)
end
end
