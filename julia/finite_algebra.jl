module FiniteAlgebra
export permutation_compose, permutation_inverse, finite_permutation_group, finite_permutation_subgroup,
       exact_gcd, modular_arithmetic, finite_modular_ring, check_finite_group_table
integer(x,lo,hi)=(x isa Integer&&!(x isa Bool)&&lo<=x<=hi) ? Int(x) : throw(ArgumentError("integer bound"))
function perm(p,n)
    p isa AbstractVector&&length(p)==n||throw(ArgumentError("permutation degree"))
    q=[integer(x,0,n-1) for x in p]
    length(Set(q))==n||throw(ArgumentError("distinct images required"));q
end
compose(p,q)=[p[i+1] for i in q]
function inverse(p)
    a=zeros(Int,length(p));for (i,j) in enumerate(p);a[j+1]=i-1;end;a
end
function permutation_compose(p,q)
    p isa AbstractVector||throw(ArgumentError("permutation needed"))
    n=integer(length(p),1,5);compose(perm(p,n),perm(q,n))
end
function permutation_inverse(p)
    p isa AbstractVector||throw(ArgumentError("permutation needed"))
    inverse(perm(p,integer(length(p),1,5)))
end
function partition(n,cls)
    seen=Set{Int}();out=Vector{Vector{Int}}()
    for i in 0:n-1
        if !(i in seen)
            c=sort!(unique(cls(i)));union!(seen,c);push!(out,c)
        end
    end
    out
end
function finite_permutation_group(n,generators)
    n=integer(n,1,5)
    generators isa AbstractVector&&length(generators)<=12||throw(ArgumentError("generator bound"))
    gs=[perm(g,n) for g in generators];elements=[collect(0:n-1)]
    lookup=Dict(Tuple(elements[1])=>0)
    i=1
    while i<=length(elements)
        for g in gs
            q=compose(elements[i],g);k=Tuple(q)
            if !haskey(lookup,k)
                length(elements)<120||error("closure bound")
                lookup[k]=length(elements);push!(elements,q)
            end
        end
        i+=1
    end
    table=[[lookup[Tuple(compose(p,q))] for q in elements] for p in elements]
    inv=[lookup[Tuple(inverse(p))] for p in elements];sz=length(elements)
    orbits=partition(n,i->[p[i+1] for p in elements])
    classes=partition(sz,i->[table[table[g+1][i+1]+1][inv[g+1]+1] for g in 0:sz-1])
    (degree=n,elements=elements,table=table,identity=0,inverses=inv,orbits=orbits,conjugacyClasses=classes,
     abelian=all(table[i][j]==table[j][i] for i in 1:sz,j in 1:sz))
end
function finite_permutation_subgroup(n,generators,subset)
    group=finite_permutation_group(n,generators);t,inv=group.table,group.inverses;sz=length(t)
    subset isa AbstractVector&&length(subset)<=sz||throw(ArgumentError("subgroup indices"))
    h=[integer(i,0,sz-1) for i in subset];H=Set(h)
    length(H)==length(h)||throw(ArgumentError("duplicate subgroup index"))
    if !(0 in H&&all(inv[i+1] in H&&all(t[i+1][j+1] in H for j in h) for i in h))
        return (isSubgroup=false,normal=false,leftCosets=Vector{Vector{Int}}(),rightCosets=Vector{Vector{Int}}(),quotientTable=nothing)
    end
    left=partition(sz,g->[t[g+1][i+1] for i in h]);right=partition(sz,g->[t[i+1][g+1] for i in h])
    normal=all(t[t[g+1][i+1]+1][inv[g+1]+1] in H for i in h,g in 0:sz-1)
    quotient=nothing
    if normal
        idx=Dict(g=>i-1 for (i,c) in enumerate(left) for g in c)
        quotient=[[idx[t[c[1]+1][d[1]+1]] for d in left] for c in left]
    end
    (isSubgroup=true,normal=normal,leftCosets=left,rightCosets=right,quotientTable=quotient)
end
function exact_gcd(a,b)
    a,b=abs(integer(a,-10^6,10^6)),abs(integer(b,-10^6,10^6))
    while b!=0;a,b=b,rem(a,b);end;a
end
function inverse_mod(a,m)
    for b in 0:m-1
        rem(a*b,m)==1&&return b
    end
    nothing
end
function modular_arithmetic(m,a,b)
    m=integer(m,2,64);a,b=mod(integer(a,-10^6,10^6),m),mod(integer(b,-10^6,10^6),m)
    (a=a,b=b,sum=mod(a+b,m),product=mod(a*b,m),negative=mod(-a,m),gcd=exact_gcd(a,m),inverse=inverse_mod(a,m))
end
function finite_modular_ring(m)
    m=integer(m,2,64);r=0:m-1;inv=[inverse_mod(a,m) for a in r]
    (modulus=m,add=[[mod(a+b,m) for b in r] for a in r],multiply=[[mod(a*b,m) for b in r] for a in r],
      inverses=inv,units=[a for a in r if inv[a+1]!==nothing],field=all(x->x!==nothing,inv[2:end]))
end
function check_finite_group_table(table,e,inv)
    table isa AbstractVector||throw(ArgumentError("table required"))
    n=integer(length(table),1,120);e=integer(e,0,n-1)
    function row(r)
        r isa AbstractVector&&length(r)==n||throw(ArgumentError("table row length"))
        [integer(x,0,n-1) for x in r]
    end
    t=[row(r) for r in table];iv=row(inv)
    for a in 0:n-1
        t[e+1][a+1]==a&&t[a+1][e+1]==a&&t[iv[a+1]+1][a+1]==e&&t[a+1][iv[a+1]+1]==e||return false
        for b in 0:n-1,c in 0:n-1
            t[t[a+1][b+1]+1][c+1]==t[a+1][t[b+1][c+1]+1]||return false
        end
    end
    true
end

end
