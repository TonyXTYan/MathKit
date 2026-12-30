module SimplicialHomologyBackend
export simplicial_homology,simplicial_circle_degree
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function arr(v,lo,hi)
    v isa AbstractVector && lo<=length(v)<=hi || throw(ArgumentError("shape"))
    v
end
function closure(facets)
    sets=[Set{Tuple{Vararg{Int64}}}() for _ in 1:3]
    for raw in arr(facets,0,32)
        f=sort([integer(x,0,31) for x in arr(raw,1,3)])
        length(unique(f))==length(f) || throw(ArgumentError("duplicate vertex in simplex"))
        for m in 1:((1<<length(f))-1)
            v=Tuple(f[i] for i in eachindex(f) if m&(1<<(i-1))!=0);push!(sets[length(v)],v)
        end
    end
    [[collect(v) for v in sort!(collect(s))] for s in sets]
end
function boundary(domain,rng)
    index=Dict(Tuple(v)=>i-1 for (i,v) in enumerate(rng))
    [sort([[index[Tuple(v[j] for j in eachindex(v) if j!=i)],isodd(i) ? 1 : -1] for i in eachindex(v)];by=first) for v in domain]
end
function check_chain(b1,b2,n)
    for col in b2
        v=zeros(Int64,n)
        for (i,s) in col, (j,t) in b1[i+1]
            v[j+1]+=s*t
        end
        all(iszero,v) || error("integer boundary squared certificate")
    end
end
bit(i)=UInt128(1)<<i
has(v,i)=v&bit(i)!=0
mask(col)=foldl((m,e)->xor(m,bit(e[1])),col;init=UInt128(0))
support(v,n)=[i for i in 0:n-1 if has(v,i)]
basis(n)=fill!(Vector{Union{Nothing,Tuple{UInt128,UInt128}}}(undef,n),nothing)
function insert(v,b,combo=UInt128(0))
    for p in length(b)-1:-1:0
        if has(v,p)
            if b[p+1]===nothing
                b[p+1]=(v,combo);return true,combo
            end
            w,c=b[p+1];v=xor(v,w);combo=xor(combo,c)
        end
    end
    false,combo
end
function reduction(columns,n)
    b=basis(n);image=UInt128[];kernel=UInt128[]
    for (j,v) in enumerate(columns)
        independent,combo=insert(v,b,bit(j-1))
        independent ? push!(image,v) : push!(kernel,combo)
    end
    image,kernel
end
function simplicial_homology(facets)
    simplices=closure(facets);n=length.(simplices)
    b1=boundary(simplices[2],simplices[1]);b2=boundary(simplices[3],simplices[2]);check_chain(b1,b2,n[1])
    red=[reduction(fill(UInt128(0),n[1]),0),reduction(mask.(b1),n[1]),reduction(mask.(b2),n[2]),reduction(UInt128[],n[3])]
    H=Vector{Vector{Vector{Int64}}}();C=similar(H,0);B=similar(H,0);betti=Int64[]
    for k in 1:3
        piv=basis(n[k]);image=red[k+1][1];kernel=red[k][2];rep=UInt128[]
        for m in image
            first(insert(m,piv)) || error("boundary basis certificate")
        end
        for m in kernel
            first(insert(m,piv)) && push!(rep,m)
        end
        length(rep)==n[k]-length(red[k][1])-length(image) || error("rank/nullity certificate")
        push!(H,[support(m,n[k]) for m in rep]);push!(C,[support(m,n[k]) for m in kernel]);push!(B,[support(m,n[k]) for m in image]);push!(betti,length(rep))
    end
    euler=n[1]-n[2]+n[3];euler==betti[1]-betti[2]+betti[3] || error("Euler certificate")
    (;simplices,boundaryMatrices=[b1,b2],ranks=[length(red[2][1]),length(red[3][1])],betti,euler,cycleBasis=C,boundaryBasis=B,homologyRepresentatives=H)
end
function simplicial_circle_degree(size,path)
    n=integer(size,3,32);p=[integer(x,0,n-1) for x in arr(path,2,257)]
    first(p)==last(p) || throw(ArgumentError("path must be explicitly closed"))
    steps=Int64[];coeff=zeros(Int64,n)
    for (a,b) in zip(p[1:end-1],p[2:end])
        if a==b
            push!(steps,0)
        elseif mod(a+1,n)==b
            push!(steps,1);coeff[a+1]+=1
        elseif mod(b+1,n)==a
            push!(steps,-1);coeff[b+1]-=1
        else
            throw(ArgumentError("not a target edge"))
        end
    end
    net=sum(steps);degree,rem=divrem(net,n)
    rem==0 && all(==(degree),coeff) || error("degree certificate")
    (;steps,edgeCoefficients=coeff,degree,collapsedEdges=count(iszero,steps),netSteps=net)
end
end
