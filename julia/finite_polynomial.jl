module FinitePolynomial
export polynomial_division,buchberger_certificate,quadratic_extension
const PRIMES=(2,3,5,7,11,13,17,19,23,29,31)
const CAP=12;const N=91;const MAX_BASIS=8
const MON=[(x,d-x) for d in 0:CAP for x in 0:d]
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function prime(p)
    p=integer(p,2,31);p in PRIMES || throw(ArgumentError("supported prime"));p
end
function listing(a,lo,hi)
    a isa AbstractVector && lo<=length(a)<=hi || throw(ArgumentError("shape"));a
end
zeroPoly()=zeros(Int64,N)
function idx(x,y)
    d=x+y;d<=CAP || throw(ArgumentError("resource cap: total degree"));div(d*(d+1),2)+x+1
end
function inverseMod(a,p)
    x=mod(a,p)
    for i in 1:p-1
        if mod(x*i,p)==1;return i;end
    end
    throw(ArgumentError("noninvertible coefficient"))
end
function parsePoly(a,p)
    r=zeroPoly()
    for t in listing(a,0,32)
        l=listing(t,3,3);x=integer(l[1],0,6);y=integer(l[2],0,6);c=integer(l[3],1-p,p-1)
        x+y<=6 || throw(ArgumentError("input total degree"));j=idx(x,y);r[j]=mod(r[j]+c,p)
    end
    r
end
terms(a)=[[MON[i]...,a[i]] for i in N:-1:1 if a[i]!=0]
lead(a)=something(findlast(!iszero,a),0)
function addshift!(a,b,x,y,c,p)
    for (i,z) in enumerate(b)
        if z!=0
            u,v=MON[i];j=idx(x+u,y+v);a[j]=mod(a[j]+c*z,p)
        end
    end
end
scale(a,c,p)=mod.(a*c,p)
function divide(f,basis,p)
    any(g->lead(g)==0,basis) && throw(ArgumentError("zero divisor polynomial"))
    h=copy(f);r=zeroPoly();q=[zeroPoly() for _ in basis];steps=0
    while lead(h)>0
        k=lead(h);x,y=MON[k];c=h[k];used=false
        for (j,g) in enumerate(basis)
            l=lead(g);u,v=MON[l]
            if u<=x&&v<=y
                s=mod(c*inverseMod(g[l],p),p);i=idx(x-u,y-v);q[j][i]=mod(q[j][i]+s,p);addshift!(h,g,x-u,y-v,-s,p);used=true;break
            end
        end
        if !used;r[k]=c;h[k]=0;end
        steps+=1
        lead(h)<k&&steps<=N || error("leading decrease certificate")
    end
    check=copy(r)
    for (j,Q) in enumerate(q),(i,c) in enumerate(Q)
        if c!=0;addshift!(check,basis[j],MON[i]...,c,p);end
    end
    check==f && !any(any(begin u,v=MON[lead(g)];u<=x&&v<=y end for g in basis) for (x,y,_) in terms(r)) || error("division certificate")
    q,r,steps
end
divresult(d)=(;quotients=terms.(d[1]),remainder=terms(d[2]),steps=d[3])
function polynomial_division(characteristic,dividend,divisors)
    p=prime(characteristic);f=parsePoly(dividend,p);g=[parsePoly(a,p) for a in listing(divisors,1,6)];d=divide(f,g,p)
    (;normalizedDividend=terms(f),normalizedDivisors=terms.(g),divresult(d)...)
end
function sPoly(a,b,p)
    x,y=MON[lead(a)];u,v=MON[lead(b)];X=max(x,u);Y=max(y,v);idx(X,Y)
    s=zeroPoly();addshift!(s,a,X-x,Y-y,inverseMod(a[lead(a)],p),p);addshift!(s,b,X-u,Y-v,-inverseMod(b[lead(b)],p),p);s
end
function buchberger_certificate(characteristic,generators,target)
    p=prime(characteristic);f=parsePoly(target,p);initial=[parsePoly(a,p) for a in listing(generators,1,4)]
    any(a->lead(a)==0,initial) && throw(ArgumentError("zero generator polynomial"))
    initialScales=[inverseMod(a[lead(a)],p) for a in initial];basis=[scale(a,c,p) for (a,c) in zip(initial,initialScales)]
    queue=[(i,j) for j in 1:length(basis) for i in 1:j-1];construction=[];next=1
    while next<=length(queue)
        i,j=queue[next];next+=1;s=sPoly(basis[i],basis[j],p);d=divide(s,basis,p);r=d[2]
        if lead(r)>0
            length(basis)<MAX_BASIS || throw(ArgumentError("resource cap: basis size"))
            factor=inverseMod(r[lead(r)],p);addedIndex=length(basis)
            push!(construction,(;pair=[i-1,j-1],sPolynomial=terms(s),divresult(d)...,scaleFactor=factor,addedIndex))
            push!(basis,scale(r,factor,p));append!(queue,[(a,addedIndex+1) for a in 1:addedIndex])
        end
    end
    pairs=[]
    for j in 1:length(basis),i in 1:j-1
        s=sPoly(basis[i],basis[j],p);d=divide(s,basis,p);lead(d[2])==0 || error("Buchberger certificate")
        push!(pairs,(;pair=[i-1,j-1],sPolynomial=terms(s),divresult(d)...))
    end
    q,r,steps=divide(f,basis,p)
    (;normalizedGenerators=terms.(initial),initialScales,basis=terms.(basis),construction,pairs,normalizedTarget=terms(f),targetQuotients=terms.(q),targetRemainder=terms(r),targetSteps=steps,member=lead(r)==0)
end
function quadratic_extension(characteristic,modulus,left,right)
    p=prime(characteristic)
    read(a)=[mod(integer(x,1-p,p-1),p) for x in listing(a,2,2)]
    v,u=read(modulus);a=read(left);b=read(right)
    all(x->mod(x*x+u*x+v,p)!=0,0:p-1) || throw(ArgumentError("reducible quadratic"))
    mul(a,b)=[mod(a[1]*b[1]-v*a[2]*b[2],p),mod(a[1]*b[2]+a[2]*b[1]-u*a[2]*b[2],p)]
    conjugate(a)=[mod(a[1]-u*a[2],p),mod(-a[2],p)]
    norm(a)=mod(a[1]^2-u*a[1]*a[2]+v*a[2]^2,p)
    trace(a)=mod(2*a[1]-u*a[2],p)
    function inverse(a)
        all(iszero,a) && return nothing
        z=inverseMod(norm(a),p);r=mod.(z*conjugate(a),p);mul(a,r)==[1,0] || error("field inverse certificate");r
    end
    function power(a,k)
        r=[1,0]
        while k>0
            if isodd(k);r=mul(r,a);end
            a=mul(a,a);k=div(k,2)
        end
        r
    end
    product=mul(a,b);ca=conjugate(a);cb=conjugate(b);fa=power(a,p);fb=power(b,p);na=norm(a);nb=norm(b);np=norm(product)
    ca==fa&&cb==fb&&np==mod(na*nb,p)&&mul(a,ca)==[na,0]&&mul(b,cb)==[nb,0] || error("quadratic field certificate")
    (;modulus=[v,u,1],left=a,right=b,sum=mod.(a+b,p),product,leftConjugate=ca,rightConjugate=cb,leftFrobenius=fa,rightFrobenius=fb,traces=[trace(a),trace(b)],norms=[na,nb,np],leftInverse=inverse(a),rightInverse=inverse(b))
end
end
