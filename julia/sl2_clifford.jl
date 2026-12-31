module Sl2Clifford
export sl2_representation,sl2_tensor_decomposition,clifford_product,clifford_rotor
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function vector(a,n,lo,hi)
    a isa AbstractVector && length(a)==n || throw(ArgumentError("shape"))
    [integer(x,lo,hi) for x in a]
end
rational(n)=n==1 ? "1" : "1/"*string(n)
function sl2_representation(highestWeight)
    m=integer(highestWeight,0,12);w=Int64[];e=Int64[];f=Int64[];g=String[];c=Int64[];q=Int64[]
    for k in 0:m
        h=m-2*k;ef=(m-k)*(k+1);fe=k*(m-k+1)
        push!(w,h);push!(e,k);push!(f,m-k);push!(g,rational(binomial(m,k)));push!(c,ef-fe);push!(q,h*h+2*(ef+fe))
    end
    c==w && all(==(m*(m+2)),q) || error("sl2 certificate")
    (;highestWeight=m,dimension=m+1,weights=w,raising=e,lowering=f,metricDiagonal=g,commutatorDiagonal=c,casimirDiagonal=q)
end
function tensor_apply(v,m,n,raising)
    r=zeros(Int64,length(v));d=n+1
    for i in 0:m,j in 0:n
        k=i*d+j+1;c=v[k]
        if raising
            if i>0;r[k-d]+=i*c;end
            if j>0;r[k-1]+=j*c;end
        else
            if i<m;r[k+d]+=(m-i)*c;end
            if j<n;r[k+1]+=(n-j)*c;end
        end
    end
    r
end
sparse(v)=[[i-1,x] for (i,x) in enumerate(v) if x!=0]
function sl2_tensor_decomposition(first,second)
    m=integer(first,0,6);n=integer(second,0,6);dimension=(m+1)*(n+1);summands=[]
    for k in 0:min(m,n)
        h=m+n-2*k;w=zeros(Int64,dimension)
        for i in 0:k;w[i*(n+1)+k-i+1]=(-1)^i*binomial(k,i);end
        previous=zeros(Int64,dimension);tower=[]
        for r in 0:h
            factor=r*(h-r+1)
            any(!iszero,w) && tensor_apply(w,m,n,true)==previous*factor &&
             all(x==0||m+n-2*(div(i-1,n+1)+mod(i-1,n+1))==h-2*r for (i,x) in enumerate(w)) || error("ladder certificate")
            push!(tower,sparse(w));previous=w;w=tensor_apply(w,m,n,false)
        end
        all(iszero,w) || error("lowest weight certificate")
        push!(summands,(;highestWeight=h,casimir=h*(h+2),tower))
    end
    sum(length(s.tower) for s in summands)==dimension || error("dimension certificate")
    (;dimension,summands)
end
function bladesign(a,b,sig)
    z=1
    for (j,s) in enumerate(sig)
        i=j-1
        if a&(1<<i)!=0
            if isodd(count_ones(b&((1<<i)-1)));z=-z;end
            if b&(1<<i)!=0;z*=s;end
        end
    end
    z
end
function gp(a,b,sig)
    r=zeros(Int64,length(a))
    for (i,x) in enumerate(a),(j,y) in enumerate(b)
        r[xor(i-1,j-1)+1]+=bladesign(i-1,j-1,sig)*x*y
    end
    r
end
rev(a)=[isodd(div(count_ones(i-1)*(count_ones(i-1)-1),2)) ? -x : x for (i,x) in enumerate(a)]
cmul(a,b)=[a[1]*b[1]-a[2]*b[2],a[1]*b[2]+a[2]*b[1]]
mm(a,b)=[cmul(a[2*i-1],b[j])+cmul(a[2*i],b[j+2]) for i in 1:2 for j in 1:2]
function pauli_map(a)
    sigmas=[[[0,0],[1,0],[1,0],[0,0]],[[0,0],[0,-1],[0,1],[0,0]],[[1,0],[0,0],[0,0],[-1,0]]]
    out=[[0,0] for _ in 1:4]
    for (i,x) in enumerate(a)
        p=[[1,0],[0,0],[0,0],[1,0]]
        for j in 0:2
            if (i-1)&(1<<j)!=0;p=mm(p,sigmas[j+1]);end
        end
        out=[u+x*v for (u,v) in zip(out,p)]
    end
    out
end
function clifford_product(signature,left,right)
    signature isa AbstractVector && 1<=length(signature)<=4 || throw(ArgumentError("signature"))
    sig=vector(signature,length(signature),-1,1);all(!iszero,sig) || throw(ArgumentError("nondegenerate signature"))
    d=1<<length(sig);a=vector(left,d,-16,16);b=vector(right,d,-16,16)
    product=gp(a,b,sig);reverseA=rev(a);reverseB=rev(b);reverseProduct=rev(product)
    reverseProduct==gp(reverseB,reverseA,sig) || error("reversion certificate")
    pauliRepresentation=nothing
    if sig==[1,1,1]
        A=pauli_map(a);B=pauli_map(b);P=pauli_map(product);Q=mm(A,B)
        P==Q || error("Pauli certificate")
        pauliRepresentation=(;left=A,right=B,product=P,matrixProduct=Q)
    end
    (;product,reverseA,reverseB,reverseProduct,normA=gp(a,reverseA,sig),normB=gp(b,reverseB,sig),pauliRepresentation)
end

function clifford_rotor(raw,vector_input,after=nothing)
    sig=[1,1,1];v=vector(vector_input,3,-16,16)
    embed(q)=[q[1],0,0,-q[4],0,q[3],-q[2],0]
    extract(r)=[r[1],-r[7],r[6],-r[4]]
    dot(a,b)=sum(x*y for (x,y) in zip(a,b))
    tr(a)=[[a[i][j] for i in eachindex(a)] for j in eachindex(a[1])]
    mm(a,b)=[[dot(row,col) for col in tr(b)] for row in a]
    ck(ok)=ok||error("rotor certificate")
    basis=[[1,0,0],[0,1,0],[0,0,1]]
    function evaluate(r)
        s=dot(r,r);s!=0||throw(ArgumentError("zero rotor"))
        rr=rev(r);ck(s<=1048576&&gp(r,rr,sig)==[s,0,0,0,0,0,0,0])
        function act(w,p,q)
            x,y,z=w;u=gp(gp(p,[0,x,y,0,z,0,0,0],sig),q,sig)
            ck(all(i->u[i]==0,[1,4,6,7,8]));u[[2,3,5]]
        end
        m=tr([act(w,r,rr) for w in basis]);mt=tr(m)
        ck(mm(mt,m)==[[i==j ? s*s : 0 for j in 1:3] for i in 1:3])
        a,b,c=[Int128.(row) for row in m]
        ck(a[1]*(b[2]*c[3]-b[3]*c[2])-a[2]*(b[1]*c[3]-b[3]*c[1])+a[3]*(b[1]*c[2]-b[2]*c[1])==Int128(s)^3)
        ck(tr([act(w,rr,r) for w in basis])==mt)
        action=act(v,r,rr);ck(action==[dot(row,v) for row in m])
        (raw=extract(r),denominator=s,matrixNumerator=m,actionNumerator=action,inverseRaw=extract(rr),inverseMatrixNumerator=mt)
    end
    r=embed(vector(raw,4,-16,16));first=evaluate(r);composition=nothing
    if after!==nothing
        t=embed(vector(after,4,-16,16));second=evaluate(t);u=gp(t,r,sig)
        ck(all(i->u[i]==0,[2,3,5,8]));combined=evaluate(u)
        ck(combined.denominator==first.denominator*second.denominator&&combined.matrixNumerator==mm(second.matrixNumerator,first.matrixNumerator))
        composition=(after=second,combined=combined)
    end
    (;first,composition)
end
end
