module SturmRootIsolation
export sturm_root_count,isolate_sturm_roots
const CAP=Int128(2)^35
bounded(x,a,b)=x isa Integer && !(x isa Bool) && a<=x<=b ? Int128(x) : throw(ArgumentError("bounded integer"))
function rat(a,b)
    g=gcd(a,b); (a÷g,b÷g)
end
function trim(p)
    p=copy(p)
    while length(p)>1 && iszero(last(p)); pop!(p); end
    p
end
zero_poly(p)=p==[0]
function prim(p,positive=false)
    p=trim(p); zero_poly(p) && return p
    g=foldl(gcd,p;init=Int128(0)); p=p.÷g
    positive && last(p)<0 && (p=-p)
    any(x->abs(x)>CAP,p) && throw(ArgumentError("primitive coefficient cap exceeded"))
    p
end
function polynomial(p)
    p isa AbstractVector && 1<=length(p)<=5 || throw(ArgumentError("degree at most four"))
    c=trim(Int128[bounded(x,-1000,1000) for x in p])
    zero_poly(c) && throw(ArgumentError("zero polynomial has infinitely many roots"))
    c
end
deriv(p)=length(p)==1 ? Int128[0] : Int128[(i-1)*p[i] for i in 2:length(p)]
function prem(a,b)
    zero_poly(b) && error("zero pseudo divisor")
    r=prim(a); l=last(b); s=sign(l); steps=0
    while !zero_poly(r) && length(r)>=length(b)
        k=length(r)-length(b); t=last(r); out=abs(l).*r
        for j in eachindex(b);out[j+k]-=s*t*b[j];end
        n=prim(out)
        !zero_poly(n) && length(n)>=length(r) && error("pseudo degree")
        r=n;steps+=1;steps>5 && error("pseudo fuel")
    end
    r
end
function poly_gcd(a,b)
    a,b=prim(a,true),prim(b,true);steps=0
    while !zero_poly(b)
        a,b=b,prim(prem(a,b),true);steps+=1;steps>5 && error("gcd fuel")
    end
    a
end
function exact_quot(a,b)
    r=copy(a);out=zeros(Int128,max(1,length(a)-length(b)+1));l=last(b);steps=0
    while !zero_poly(r) && length(r)>=length(b)
        k=length(r)-length(b);t=last(r);iszero(rem(t,l)) || error("nonintegral quotient")
        v=t÷l;out[k+1]=v
        for j in eachindex(b);r[j+k]-=v*b[j];end
        r=trim(r); any(x->abs(x)>CAP,r) && throw(ArgumentError("quotient intermediate cap"))
        steps+=1;steps>5 && error("quotient fuel")
    end
    zero_poly(r) || error("nonzero quotient remainder")
    prim(out,true)
end
function prepare(c)
    original=polynomial(c);p=prim(original,true);g=poly_gcd(p,deriv(p));sf=exact_quot(p,g);chain=[sf]
    if length(sf)>1
        push!(chain,prim(deriv(sf)))
        while length(last(chain))>1
            r=prem(chain[end-1],last(chain));zero_poly(r) && error("zero Sturm remainder")
            push!(chain,prim(-r));length(chain)>5 && error("Sturm fuel")
        end
    end
    (;original,sf,g,chain)
end
function evalnum(p,n,d)
    v=last(p);power=d
    for c in Iterators.reverse(p[1:end-1]);v=v*n+c*power;power*=d;end
    v
end
function side_sign(p,n,d,side)
    k=0;v=evalnum(p,n,d)
    while iszero(v)
        p=deriv(p);k+=1;(zero_poly(p)||k>4) && error("zero Sturm member")
        v=evalnum(p,n,d)
    end
    Int(sign(v))*(side<0 && isodd(k) ? -1 : 1)
end
function variation(chain,n,d,side)
    s=[side_sign(p,n,d,side) for p in chain]
    s,sum((s[i]!=s[i+1] for i in 1:length(s)-1);init=0)
end
function endpoint(n,d)
    d=bounded(d,1,65536);n=bounded(n,-1048576,1048576)
    abs(n)<=16d || throw(ArgumentError("endpoint outside [-16,16]"))
    n,d
end
function root_count(p,l,ld,r,rd)
    l*rd<r*ld || throw(ArgumentError("strict endpoint order"))
    ls,lv=variation(p.chain,l,ld,1);rs,rv=variation(p.chain,r,rd,-1);op=lv-rv
    left=iszero(evalnum(p.sf,l,ld));right=iszero(evalnum(p.sf,r,rd))
    0<=op && op+left+right<=length(p.sf)-1 || error("count invariant")
    (;left=rat(l,ld),right=rat(r,rd),leftLimitSigns=ls,rightLimitSigns=rs,leftVariation=lv,rightVariation=rv,openCount=op,leftRoot=left,rightRoot=right,closedCount=op+left+right)
end
metadata(p)=(;squareFreeCoefficients=p.sf,gcdCoefficients=p.g,gcdDegree=length(p.g)-1,sturmChain=p.chain,distinctRoots=true)
function sturm_root_count(c,ln,ld,rn,rd)
    p=prepare(c);l,ld=endpoint(ln,ld);r,rd=endpoint(rn,rd)
    (;metadata(p)...,root_count(p,l,ld,r,rd)...,certificateValid=true)
end
function multiplicity(p,n,d)
    a=p.original;k=0
    while iszero(evalnum(a,n,d))
        a=deriv(a);k+=1;(zero_poly(a)||k>4)&&error("multiplicity fuel")
    end
    k
end
function isolate_sturm_roots(c,left,right,depth)
    p=prepare(c);l=bounded(left,-16,16);r=bounded(right,-16,16);target=Int(bounded(depth,1,16));one_=Int128(1)
    root=root_count(p,l,one_,r,one_);points=NamedTuple[];intervals=NamedTuple[];visited=Ref(0)
    point(n,d)=push!(points,(;point=rat(n,d),multiplicity=multiplicity(p,n,d)))
    root.leftRoot && point(l,one_)
    function visit(a,b,d,level,count)
        count.openCount==0 && return
        visited[]+=1;visited[]>4*(target+1) && error("isolation fuel")
        if level==target
            push!(intervals,(;count...,depth=level,status=count.openCount==1 ? "isolated" : "unresolved-cluster"));return
        end
        m=a+b;den=2d;lo=2a;hi=2b;cl=root_count(p,lo,den,m,den);cr=root_count(p,m,den,hi,den);mid=cl.rightRoot
        mid==cr.leftRoot && cl.openCount+cr.openCount+mid==count.openCount || error("split conservation")
        visit(lo,m,den,level+1,cl);mid && point(m,den);visit(m,hi,den,level+1,cr)
    end
    visit(l,r,one_,0,root);root.rightRoot && point(r,one_)
    length(points)+sum((v.openCount for v in intervals);init=0)==root.closedCount || error("isolation count conservation")
    (;metadata(p)...,root...,depth=target,visited=visited[],points,intervals,status=any(v->v.openCount>1,intervals) ? "unresolved-clusters" : "isolated",certificateValid=true)
end
end
