module PersistentHomologyBackend
include("simplicial_homology.jl")
using .SimplicialHomologyBackend: simplicial_homology
export persistent_simplicial_homology
integer=SimplicialHomologyBackend.integer
arr=SimplicialHomologyBackend.arr
bit(i)=UInt128(1)<<i
top(m)=127-leading_zeros(m)
support(m,n)=[i for i in 0:n-1 if m&bit(i)!=0]
function apply(cols,m)
    r=UInt128(0)
    while m!=0
        i=top(m);r=xor(r,cols[i+1]);m=xor(m,bit(i))
    end
    r
end
function persistent_simplicial_homology(filtered_facets)
    facets=[(sort([integer(x,0,31) for x in arr(raw[1],1,3)]),integer(raw[2],-1000,1000)) for raw in (arr(r,2,2) for r in arr(filtered_facets,0,32))]
    parent=simplicial_homology([s for (s,l) in facets])
    ss=sort([(minimum(l for (f,l) in facets if all(x->x in f,s)),d-1,Tuple(s),k) for (d,grade) in enumerate(parent.simplices) for (k,s) in enumerate(grade)])
    n=length(ss);n<=120||throw(ArgumentError("global simplex cap"))
    index=Dict(s[3]=>i-1 for (i,s) in enumerate(ss))
    D=UInt128[]
    for (j,(l,d,s,k)) in enumerate(ss)
        m=UInt128(0)
        if d>0
            for (i,_) in parent.boundaryMatrices[d][k]
                q=index[Tuple(parent.simplices[d][i+1])];q<j-1||error("filtration order");m=xor(m,bit(q))
            end
        end
        push!(D,m)
    end
    R=UInt128[];V=UInt128[];piv=fill(-1,n)
    for (jj,orig) in enumerate(D)
        j=jj-1;r=orig;v=bit(j);steps=0
        apply(D,r)==0||error("chain condition")
        while r!=0 && piv[top(r)+1]!=-1
            p=top(r);k=piv[p+1];r=xor(r,R[k+1]);v=xor(v,V[k+1]);steps+=1
            ((r!=0&&top(r)>=p)||steps>n)&&error("pivot descent")
        end
        apply(D,v)==r&&top(v)==j||error("companion certificate")
        if r!=0
            i=top(r);i<j&&R[i+1]==0&&ss[i+1][2]+1==ss[j+1][2]||error("pair certificate")
            piv[i+1]=j
        end
        push!(R,r);push!(V,v)
    end
    intervals=NamedTuple[]
    for i in 0:n-1
        R[i+1]!=0&&continue
        j=piv[i+1];l,d,s,k=ss[i+1];finite=j!=-1;rep=finite ? R[j+1] : V[i+1]
        top(rep)==i&&apply(D,rep)==0||error("cycle certificate")
        if !finite
            r=rep
            while r!=0&&piv[top(r)+1]!=-1
                r=xor(r,R[piv[top(r)+1]+1])
            end
            r!=0||error("nonboundary certificate")
        end
        death=finite ? ss[j+1][1] : nothing
        push!(intervals,(dimension=d,birthIndex=i,birthLevel=l,deathIndex=finite ? j : nothing,deathLevel=death,status=finite ? (death==l ? "ephemeral" : "finite") : "infinite",representative=support(rep,n),boundingWitness=finite ? support(V[j+1],n) : nothing))
    end
    levels=NamedTuple[]
    for l in unique(first.(ss))
        betti=[count(b->b.dimension==d&&b.birthLevel<=l&&(b.deathLevel===nothing||l<b.deathLevel),intervals) for d in 0:2]
        betti==simplicial_homology([s for (s,t) in facets if t<=l]).betti||error("level Betti certificate")
        push!(levels,(level=l,betti=betti))
    end
    (simplices=[(simplex=collect(s),dimension=d,level=l) for (l,d,s,k) in ss],boundaryColumns=[support(m,n) for m in D],reducedColumns=[support(m,n) for m in R],companionColumns=[support(m,n) for m in V],intervals=intervals,bettiAtLevels=levels)
end
end
