module GrassmannKoszul
export grassmann_algebra,koszul_complex,koszul_chain_composition
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function vector(a,n,lo,hi)
    a isa AbstractVector && length(a)==n || throw(ArgumentError("shape"))
    [integer(x,lo,hi) for x in a]
end
function cov(v)
    v isa AbstractVector && 1<=length(v)<=4 || throw(ArgumentError("dimension"))
    vector(v,length(v),-16,16)
end
function bladesign(a,b)
    z=1
    for i in 0:3
        if a&(1<<i)!=0 && isodd(count_ones(b&((1<<i)-1)));z=-z;end
    end
    z
end
function unit(n,k)
    a=zeros(Int64,n);a[k+1]=1;a
end
sparse(a)=[[i-1,x] for (i,x) in enumerate(a) if x!=0]
function wedge(a,b)
    r=zeros(Int64,length(a))
    for (i,x) in enumerate(a),(j,y) in enumerate(b)
        m=i-1;n=j-1
        if m&n==0;r[(m|n)+1]+=bladesign(m,n)*x*y;end
    end
    r
end
function graded_swap(a,b)
    r=zeros(Int64,length(a))
    for (i,x) in enumerate(a),(j,y) in enumerate(b)
        m=i-1;n=j-1
        if m&n==0;r[(m|n)+1]+=(-1)^(count_ones(m)*count_ones(n))*bladesign(n,m)*x*y;end
    end
    r
end
function delta(a,v)
    r=zeros(Int64,length(a))
    for (j,x) in enumerate(a),(k,c) in enumerate(v)
        m=j-1;i=k-1
        if m&(1<<i)!=0;r[xor(m,1<<i)+1]+=(-1)^count_ones(m&((1<<i)-1))*c*x;end
    end
    r
end
parity(a)=[(-1)^count_ones(i-1)*x for (i,x) in enumerate(a)]
function grassmann_algebra(covector,left,right)
    v=cov(covector);d=1<<length(v);a=vector(left,d,-16,16);b=vector(right,d,-16,16)
    product=wedge(a,b);swapped=graded_swap(a,b);gc=product-swapped;da=delta(a,v);db=delta(b,v);dp=delta(product,v)
    rhs=wedge(da,b)+wedge(parity(a),db);dda=delta(da,v);ddb=delta(db,v)
    all(iszero,gc)&&dp==rhs&&all(iszero,dda)&&all(iszero,ddb) || error("graded differential certificate")
    (;product,gradedSwapped=swapped,gradedCommutator=gc,dLeft=da,dRight=db,dProduct=dp,leibnizRhs=rhs,dSquaredLeft=dda,dSquaredRight=ddb,berezin=[a[end],b[end],product[end],da[end],db[end]])
end
function koszul_complex(covector)
    v=cov(covector);d=length(v);N=1<<d;p=findfirst(!iszero,v)
    grades=[[m for m in 0:N-1 if count_ones(m)==k] for k in 0:d]
    differential=[[sparse(delta(unit(N,m),v)) for m in g] for g in grades]
    for m in 0:N-1
        all(iszero,delta(delta(unit(N,m),v),v)) || error("chain condition")
    end
    h=nothing;hs=nothing
    if p!==nothing
        e=unit(N,1<<(p-1));hs=v[p];h=[[sparse(wedge(e,unit(N,m))) for m in g] for g in grades]
        for m in 0:N-1
            a=unit(N,m)
            delta(wedge(e,a),v)+wedge(e,delta(a,v))==hs*a || error("contracting homotopy certificate")
        end
    end
    dimensions=length.(grades);ranks=[p===nothing||k==0 ? 0 : binomial(d-1,k-1) for k in 0:d]
    betti=[dimensions[k]-ranks[k]-(k<=d ? ranks[k+1] : 0) for k in 1:d+1]
    (;grades,dimensions,differential,ranks,betti,exact=all(iszero,betti),euler=sum((-1)^(k-1)*x for (k,x) in enumerate(dimensions)),pivot=p===nothing ? nothing : p-1,homotopyScale=hs,homotopyNumerators=h)
end
function arrow(a,d)
    a isa AbstractVector && length(a)==d || throw(ArgumentError("map shape"))
    [begin p isa AbstractVector && length(p)==2 || throw(ArgumentError("generator map"));[integer(p[1],0,d-1),integer(p[2],-4,4)] end for p in a]
end
function blade_map(g,m)
    mask=0;c=1
    for(i,(j,f)) in enumerate(g)
        if m&(1<<(i-1))!=0
            b=1<<j
            if f==0||mask&b!=0;return [0,0];end
            c*=f*bladesign(mask,b);mask|=b
        end
    end
    [mask,c]
end
function applymap(a,g)
    r=zeros(Int64,length(a))
    for(m,x)in enumerate(a)
        k,c=blade_map(g,m-1);r[k+1]+=x*c
    end
    r
end
compatible(v,w,g)=all(v[i]==g[i][2]*w[g[i][1]+1] for i in eachindex(v))
function koszul_chain_composition(source,middle,target,first,second)
    v=cov(source);d=length(v);w=vector(middle,d,-16,16);u=vector(target,d,-16,16);A=arrow(first,d);B=arrow(second,d);N=1<<d
    compatible(v,w,A)&&compatible(w,u,B) || throw(ArgumentError("incompatible differential"))
    G=[[B[j+1][1],c*B[j+1][2]] for (j,c) in A]
    a=[blade_map(A,m) for m in 0:N-1];b=[blade_map(B,m) for m in 0:N-1];g=[blade_map(G,m) for m in 0:N-1]
    q=[c*b[m+1][2]==0 ? [0,0] : [b[m+1][1],c*b[m+1][2]] for (m,c) in a]
    for m in 0:N-1
        x=unit(N,m)
        delta(applymap(x,A),w)==applymap(delta(x,v),A)&&delta(applymap(x,B),u)==applymap(delta(x,w),B)&&
        delta(applymap(x,G),u)==applymap(delta(x,v),G)&&g[m+1]==q[m+1] || error("chain map/composition certificate")
    end
    (;firstBladeMap=a,secondBladeMap=b,compositeGenerators=G,compositeBladeMap=g,sequentialBladeMap=q,commuting=true)
end
end
