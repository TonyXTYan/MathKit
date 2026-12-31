module FiniteCharacters
include("finite_algebra.jl")
using .FiniteAlgebra
export finite_representation,finite_character_decomposition
integer(x,a,b)=x isa Integer&&!(x isa Bool)&&a<=x<=b ? Int(x) : throw(ArgumentError("bounded integer"))
function readgroup(table,e,inv)
    table isa AbstractVector||throw(ArgumentError("table"));n=integer(length(table),1,24);ee=integer(e,0,n-1)
    function row(r)
        r isa AbstractVector&&length(r)==n||throw(ArgumentError("group row"))
        integer.(r,0,n-1)
    end
    t=row.(table);iv=row(inv);check_finite_group_table(t,ee,iv)||throw(ArgumentError("not a finite group"))
    seen=Set{Int}();classes=Vector{Vector{Int}}()
    for i in 0:n-1
        i in seen&&continue
        c=sort!(unique([t[t[g+1][i+1]+1][iv[g+1]+1] for g in 0:n-1]));union!(seen,c);push!(classes,c)
    end
    (t,ee,iv,n,classes)
end
function readrep(m,n)
    m isa AbstractVector&&length(m)==n&&m[1] isa AbstractVector||throw(ArgumentError("matrix count"))
    d=integer(length(m[1]),1,8)
    function z(a)
        (a isa AbstractVector||a isa Tuple)&&length(a)==2||throw(ArgumentError("complex pair"))
        Complex{Int}(integer(a[1],-16,16),integer(a[2],-16,16))
    end
    function mat(a)
        a isa AbstractVector&&length(a)==d&&all(r->r isa AbstractVector&&length(r)==d,a)||throw(ArgumentError("square matrix shape"))
        [z(a[i][j]) for i in 1:d,j in 1:d]
    end
    mat.(m),d
end
inner(a,b)=sum(conj.(a).*b)
pair(z)=[real(z),imag(z)]
function certify(g,m)
    t,e,inv,n,classes=g;R,d=readrep(m,n)
    isid(A)=all(A[i,j]==Int(i==j) for i in 1:d,j in 1:d)
    isid(R[e+1])||throw(ArgumentError("representation identity failed"))
    for a in 1:n,b in 1:n
        R[a]*R[b]==R[t[a][b]+1]||throw(ArgumentError("representation product failed"))
    end
    ch=[sum(A[i,i] for i in 1:d) for A in R];cc=[ch[c[1]+1] for c in classes]
    all(ch[j+1]==cc[i] for (i,c) in enumerate(classes) for j in c)&&all(conj(ch[i])==ch[inv[i]+1] for i in 1:n)||error("character conjugacy certificate failed")
    kernel=[i-1 for i in 1:n if isid(R[i])];z=inner(ch,ch)
    imag(z)==0&&real(z)%n==0&&real(z)>=n||error("integer norm certificate failed")
    (dimension=d,character=pair.(ch),classCharacter=pair.(cc),kernel=kernel,faithful=length(kernel)==1,characterNorm=real(z)÷n,irreducible=real(z)==n,productEntriesChecked=n*n*d*d,scalarProducts=n*n*d*d*d,certificateValid=true)
end
function finite_representation(table,e,inv,matrices)
    g=readgroup(table,e,inv);merge(certify(g,matrices),(conjugacyClasses=g[5],))
end
function finite_character_decomposition(table,e,inv,representations,target=nothing)
    g=readgroup(table,e,inv);t,ee,iv,n,classes=g
    representations isa AbstractVector&&1<=length(representations)<=n||throw(ArgumentError("candidate count"))
    reps=[certify(g,m) for m in representations];targetrep=target===nothing ? nothing : certify(g,target)
    chars=[[Complex{Int}(z...) for z in r.character] for r in reps];nums=[[inner(a,b) for b in chars] for a in chars]
    ortho=all(nums[i][j]==n*Int(i==j) for i in eachindex(nums),j in eachindex(nums))
    sd=sum(r.dimension^2 for r in reps);complete=ortho&&sd==n&&length(reps)==length(classes)
    regular=Complex{Int}[i==ee ? n : 0 for i in 0:n-1]
    reconstruct(m)=[sum(c[i]*x for (c,x) in zip(chars,m)) for i in 1:n]
    function multiplicities(c)
        out=Int[]
        for a in chars
            z=inner(a,c);imag(z)==0&&real(z)>=0&&real(z)%n==0||error("multiplicity certificate failed")
            push!(out,real(z)÷n)
        end
        out
    end
    rm=rr=tm=tr=nothing
    if complete
        rm=multiplicities(regular);rr=reconstruct(rm)
        rm==[r.dimension for r in reps]&&rr==regular||error("regular certificate failed")
        if targetrep!==nothing
            ch=[Complex{Int}(z...) for z in targetrep.character];tm=multiplicities(ch);tr=reconstruct(tm)
            tr==ch&&sum(x*r.dimension for (x,r) in zip(tm,reps))==targetrep.dimension||error("target certificate failed")
        end
    end
    q(x)=begin d=gcd(x,n);n÷d==1 ? string(x÷d) : string(x÷d,"/",n÷d) end
    (order=n,conjugacyClasses=classes,representations=reps,innerProducts=[[q.(pair(z)) for z in r] for r in nums],orthonormal=ortho,sumSquaredDimensions=sd,complete=complete,regularCharacter=pair.(regular),
     regularMultiplicities=rm,regularReconstruction=rr===nothing ? nothing : pair.(rr),target=targetrep,targetMultiplicities=tm,targetReconstruction=tr===nothing ? nothing : pair.(tr),certificateValid=true)
end
end
