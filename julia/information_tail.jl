module InformationTail
export finite_information_metrics,huffman_codebook_exact,huffman_encode_exact,huffman_decode_exact,bernoulli_cgf_reference,binomial_tail_rate_reference
const SCALE=10^6
function integer(x,l,u)
    x isa Integer&&!(x isa Bool)&&l<=x<=u||throw(ArgumentError("invalid bounded integer"));Int(x)
end
seq(x)=(x isa AbstractVector||x isa Tuple) ? x : throw(ArgumentError("expected vector"))
function weights(v)
    1<=length(seq(v))<=128||throw(ArgumentError("invalid weight vector"));a=[integer(x,0,SCALE) for x in v]
    any(!iszero,a)||throw(ArgumentError("zero mass"));a
end
function sumk(v)
    s=0.0;c=0.0
    for a in v;y=a-c;t=s+y;c=(t-s)-y;s=t;end
    s
end
function fdiv(P,Q,p,q)
    p==0&&return q/Q
    a=p*Q;b=q*P;d=a-b;d==0&&return 0.0;t=d/b
    if abs(t)<=0.125
        h=0.0;for k in 24:-1:2;h=h*t+(iseven(k) ? 1 : -1)/(k*(k-1));end;f=t*t*h
    else;r=a/b;f=r*log(r)-r+1
    end
    q/Q*f
end
function kl(p,q,P,Q)
    any(a>0&&b==0 for (a,b) in zip(p,q))&&return nothing
    sumk(fdiv(P,Q,a,b) for (a,b) in zip(p,q) if b!=0)
end
function finite_information_metrics(prior,other)
    p=weights(prior);q=weights(other);length(p)==length(q)||throw(ArgumentError("support length mismatch"))
    P=sum(p);Q=sum(q);e=sumk(v/P*log1p((P-v)/v) for v in p if v!=0);d=kl(p,q,P,Q)
    c=d===nothing ? nothing : sumk(v/P*log1p((Q-q[i])/q[i]) for (i,v) in enumerate(p) if v!=0)
    (entropy=e,crossEntropy=c,klDivergence=d,supportMismatch=d===nothing)
end
abstract type Tree end
struct Leaf <: Tree
    i::Int
end
struct Branch <: Tree
    left::Tree
    right::Tree
end
function treefor(w)
    forest=Tuple{Int,Int,Tree}[(v,i-1,Leaf(i-1)) for (i,v) in enumerate(w) if v!=0]
    while length(forest)>1
        sort!(forest,by=x->(x[1],x[2]));a=popfirst!(forest);b=popfirst!(forest)
        push!(forest,(a[1]+b[1],min(a[2],b[2]),Branch(a[3],b[3])))
    end
    forest[1]
end
function walk(t::Leaf,c,p);c[t.i+1]=isempty(p) ? "0" : p;end
function walk(t::Branch,c,p);walk(t.left,c,p*"0");walk(t.right,c,p*"1");end
function huffman_codebook_exact(input)
    w=weights(input);total,_,root=treefor(w);codes=Union{Nothing,String}[nothing for _ in w];walk(root,codes,"")
    cost=sum(v*length(c) for (v,c) in zip(w,codes) if c!==nothing);g=gcd(cost,total)
    (codes=codes,weightedBits=cost,totalWeight=total,averageBits=[cost÷g,total÷g])
end
function huffman_encode_exact(input,symbols)
    c=huffman_codebook_exact(input).codes;length(seq(symbols))<=4096||throw(ArgumentError("invalid message length"))
    parts=String[]
    for x in symbols;i=integer(x,0,length(c)-1);s=c[i+1];s===nothing&&throw(ArgumentError("zero-weight symbol"));push!(parts,s);end
    out=join(parts);length(out)<=65536||throw(ArgumentError("bit limit exceeded"));out
end
function huffman_decode_exact(input,bits)
    _,_,root=treefor(weights(input));bits isa AbstractString&&ncodeunits(bits)<=65536&&all(c=='0'||c=='1' for c in bits)||throw(ArgumentError("invalid bit string"))
    if root isa Leaf
        length(bits)<=4096&&!occursin('1',bits)||throw(ArgumentError("invalid singleton code or length"));return fill(root.i,length(bits))
    end
    out=Int[];node=root;atroot=true
    for b in bits
        node isa Branch||error("invalid code state");node=b=='0' ? node.left : node.right;atroot=false
        if node isa Leaf
            push!(out,node.i);length(out)<=4096||throw(ArgumentError("message limit exceeded"));node=root;atroot=true
        end
    end
    atroot||throw(ArgumentError("incomplete final code"));out
end
logs(p)=p<=SCALE÷2 ? (log(p/SCALE),log1p(-p/SCALE)) : (log1p(-(SCALE-p)/SCALE),log((SCALE-p)/SCALE))
function bernoulli_cgf_reference(p,theta)
    p=integer(p,0,SCALE);theta isa Real&&!(theta isa Bool)&&isfinite(theta)&&-1000<=theta<=1000||throw(ArgumentError("invalid tilt"))
    t=Float64(theta);isfinite(t)&&t==theta||throw(ArgumentError("tilt must be representable in binary64"))
    p==0&&return (cgf=0.0,tiltedMean=0.0,tiltedVariance=0.0)
    p==SCALE&&return (cgf=t,tiltedMean=1.0,tiltedVariance=0.0)
    lp,lq=logs(p);a=lq;b=lp+t;m=max(a,b);cgf=abs(t)<=0.5 ? log1p(p/SCALE*expm1(t)) : m+log1p(exp(min(a,b)-m))
    v=exp(-abs(b-a));den=1+v;mean,comp=b>=a ? (1/den,v/den) : (v/den,1/den)
    (cgf=cgf,tiltedMean=mean,tiltedVariance=mean*comp)
end
function logmass(n,k,p)
    lp,lq=logs(p);r=min(k,n-k);sumk(log1p((n-2*j+1)/j) for j in 1:r)+k*lp+(n-k)*lq
end
function direct(n,k,p,up)
    terms=[1.0];t=1.0
    for j in (up ? (k:n-1) : (k:-1:1))
        t*=up ? ((n-j)*p)/((j+1)*(SCALE-p)) : j*(SCALE-p)/((n-j+1)*p)
        push!(terms,t);t==0&&break
    end
    L=logmass(n,k,p)+log(sumk(terms));L<0||throw(ArgumentError("unresolved rounded tail"));L
end
function binomial_tail_rate_reference(n,k,p)
    n=integer(n,1,4096);k=integer(k,0,n+1);p=integer(p,0,SCALE)
    (k==0||p==SCALE&&k<=n)&&return (tail=1.0,logTail=0.0,complement=0.0,logComplement=nothing,rate=0.0,chernoffBound=1.0,logChernoff=0.0)
    (k>n||p==0)&&return (tail=0.0,logTail=nothing,complement=1.0,logComplement=0.0,rate=nothing,chernoffBound=0.0,logChernoff=nothing)
    up=k*SCALE>n*p;L=direct(n,up ? k : k-1,p,up);a=exp(L);b=-expm1(L);lb=a<=0.5 ? log1p(-a) : log(b)
    rate=up ? kl([k,n-k],[p,SCALE-p],n,SCALE) : 0.0;lc=-n*rate
    (tail=up ? a : b,logTail=up ? L : lb,complement=up ? b : a,logComplement=up ? lb : L,rate=rate,chernoffBound=exp(lc),logChernoff=lc)
end
end
