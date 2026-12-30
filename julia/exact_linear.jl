"""Exact bounded rectangular reference systems and two-dimensional maps."""
module ExactLinear
export exact_linear_system, exact_map2
const Q = Rational{BigInt}
function integer(x)
    x isa Integer && !(x isa Bool) && -1000 <= x <= 1000 ||
        throw(ArgumentError("Expected integer in [-1000,1000]"))
    Q(x)
end
function matrix(a)
    a isa AbstractMatrix && all(d -> 1 <= d <= 6, size(a)) ||
        throw(ArgumentError("Expected 1–6 rows and columns"))
    integer.(a)
end
function vector(b,m)
    b isa AbstractVector && length(b)==m || throw(ArgumentError("Expected matching right-hand side"))
    integer.(b)
end
stringq(x) = denominator(x)==1 ? string(numerator(x)) : string(numerator(x),"/",denominator(x))
rows(a) = [stringq.(a[i,:]) for i in axes(a,1)]
function exact_linear_system(A,b)
    a=matrix(A); m,n=size(a); rhs=vector(b,m)
    r=hcat(a,rhs,Q[i==j ? 1 : 0 for i in 1:m,j in 1:m])
    pivots=Int[]; operations=Vector{Vector{String}}(); k=1
    for j in 1:n
        k>m && break
        p=findfirst(i -> !iszero(r[i,j]),k:m)
        p===nothing && continue
        p+=k-1
        p!=k && push!(operations,["swap",string(k-1),string(p-1)])
        r[k,:],r[p,:]=r[p,:],r[k,:]
        r[k,j]!=1 && push!(operations,["scale",string(k-1),stringq(inv(r[k,j]))])
        r[k,:] ./= r[k,j]
        for i in 1:m
            i==k && continue
            f=r[i,j]; iszero(f) && continue
            push!(operations,["subtract",string(i-1),string(k-1),stringq(f)])
            r[i,:] .-= f .* r[k,:]
        end
        push!(pivots,j); k+=1
    end
    free=setdiff(1:n,pivots)
    bad=findfirst(i -> all(iszero,r[i,1:n]) && !iszero(r[i,n+1]),1:m)
    kernel=Vector{Vector{String}}()
    for f in free
        v=zeros(Q,n); v[f]=1
        for (i,j) in enumerate(pivots); v[j]=-r[i,f]; end
        push!(kernel,stringq.(v))
    end
    particular=zeros(Q,n)
    for (i,j) in enumerate(pivots); particular[j]=r[i,n+1]; end
    (rank=length(pivots),pivots=pivots.-1,free=free.-1,operations=operations,reduced=rows(r[:,1:n+1]),
     left=rows(r[:,n+2:end]),kernel=kernel,
     particular=bad===nothing ? stringq.(particular) : nothing,
     witness=bad===nothing ? nothing : stringq.(r[bad,n+2:end]))
end
function exact_map2(A,v)
    a=matrix(A); size(a)==(2,2)||throw(ArgumentError("Expected 2 × 2 matrix"))
    x=vector(v,2)
    (image=stringq.(a*x),determinant=stringq(a[1,1]*a[2,2]-a[1,2]*a[2,1]))
end
end
