"""Exact bounded bivariate polynomial and irreducible quadratic F_p arithmetic."""
PRIMES=(2,3,5,7,11,13,17,19,23,29,31)
CAP=12;N=(CAP+1)*(CAP+2)//2;MAX_BASIS=8
MON=[(x,d-x) for d in range(CAP+1) for x in range(d+1)]
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def prime(p):
    integer(p,2,31)
    if p not in PRIMES:raise ValueError("supported prime")
    return p
def listing(a,lo,hi):
    if not isinstance(a,(list,tuple)) or not lo<=len(a)<=hi:raise ValueError("shape")
    return a
def zero():return [0]*N
def idx(x,y):
    d=x+y
    if d>CAP:raise ValueError("resource cap: total degree")
    return d*(d+1)//2+x
def inv(a,p):
    a%=p
    for i in range(1,p):
        if a*i%p==1:return i
    raise ValueError("noninvertible coefficient")
def parse(a,p):
    r=zero()
    for t in listing(a,0,32):
        x,y,c=[integer(z,1-p if i==2 else 0,p-1 if i==2 else 6) for i,z in enumerate(listing(t,3,3))]
        if x+y>6:raise ValueError("input total degree")
        j=idx(x,y);r[j]=(r[j]+c)%p
    return r
def terms(a):return [[*MON[i],a[i]] for i in range(N-1,-1,-1) if a[i]]
def lead(a):return next((i for i in range(N-1,-1,-1) if a[i]),-1)
def add_shift(a,b,x,y,c,p):
    for i,z in enumerate(b):
        if z:
            u,v=MON[i];j=idx(x+u,y+v);a[j]=(a[j]+c*z)%p
def scale(a,c,p):return [z*c%p for z in a]
def divide(f,basis,p):
    if any(lead(g)<0 for g in basis):raise ValueError("zero divisor polynomial")
    h=f.copy();r=zero();q=[zero() for _ in basis];steps=0
    while (k:=lead(h))>=0:
        x,y=MON[k];c=h[k]
        for j,g in enumerate(basis):
            l=lead(g);u,v=MON[l]
            if u<=x and v<=y:
                s=c*inv(g[l],p)%p;i=idx(x-u,y-v);q[j][i]=(q[j][i]+s)%p;add_shift(h,g,x-u,y-v,-s,p);break
        else:r[k]=c;h[k]=0
        steps+=1
        if lead(h)>=k or steps>N:raise ArithmeticError("leading decrease certificate")
    check=r.copy()
    for j,Q in enumerate(q):
        for i,c in enumerate(Q):
            if c:add_shift(check,basis[j],*MON[i],c,p)
    if check!=f or any(any(MON[lead(g)][0]<=x and MON[lead(g)][1]<=y for g in basis) for x,y,_ in terms(r)):raise ArithmeticError("division certificate")
    return q,r,steps
def div_result(d):q,r,s=d;return dict(quotients=list(map(terms,q)),remainder=terms(r),steps=s)
def polynomial_division(characteristic,dividend,divisors):
    p=prime(characteristic);f=parse(dividend,p);g=[parse(a,p) for a in listing(divisors,1,6)]
    return dict(normalizedDividend=terms(f),normalizedDivisors=list(map(terms,g)),**div_result(divide(f,g,p)))
def s_poly(a,b,p):
    x,y=MON[lead(a)];u,v=MON[lead(b)];X=max(x,u);Y=max(y,v);idx(X,Y)
    s=zero();add_shift(s,a,X-x,Y-y,inv(a[lead(a)],p),p);add_shift(s,b,X-u,Y-v,-inv(b[lead(b)],p),p);return s
def buchberger_certificate(characteristic,generators,target):
    p=prime(characteristic);f=parse(target,p);initial=[parse(a,p) for a in listing(generators,1,4)]
    if any(lead(a)<0 for a in initial):raise ValueError("zero generator polynomial")
    initial_scales=[inv(a[lead(a)],p) for a in initial];basis=[scale(a,c,p) for a,c in zip(initial,initial_scales)]
    queue=[(i,j) for j in range(len(basis)) for i in range(j)];construction=[]
    for i,j in queue:
        s=s_poly(basis[i],basis[j],p);d=divide(s,basis,p);r=d[1]
        if lead(r)>=0:
            if len(basis)>=MAX_BASIS:raise ValueError("resource cap: basis size")
            factor=inv(r[lead(r)],p);added=len(basis)
            construction.append(dict(pair=[i,j],sPolynomial=terms(s),**div_result(d),scaleFactor=factor,addedIndex=added))
            basis.append(scale(r,factor,p));queue.extend((a,added) for a in range(added))
    pairs=[]
    for j in range(len(basis)):
        for i in range(j):
            s=s_poly(basis[i],basis[j],p);d=divide(s,basis,p)
            if lead(d[1])>=0:raise ArithmeticError("Buchberger certificate")
            pairs.append(dict(pair=[i,j],sPolynomial=terms(s),**div_result(d)))
    q,r,steps=divide(f,basis,p)
    return dict(normalizedGenerators=list(map(terms,initial)),initialScales=initial_scales,basis=list(map(terms,basis)),construction=construction,pairs=pairs,normalizedTarget=terms(f),targetQuotients=list(map(terms,q)),targetRemainder=terms(r),targetSteps=steps,member=lead(r)<0)
def quadratic_extension(characteristic,modulus,left,right):
    p=prime(characteristic);read=lambda a:[integer(x,1-p,p-1)%p for x in listing(a,2,2)]
    v,u=read(modulus);a=read(left);b=read(right)
    if any((x*x+u*x+v)%p==0 for x in range(p)):raise ValueError("reducible quadratic")
    def mul(a,b):
        x,y=a;c,d=b;return [(x*c-v*y*d)%p,(x*d+y*c-u*y*d)%p]
    def conjugate(x):a,b=x;return [(a-u*b)%p,-b%p]
    def norm(x):a,b=x;return (a*a-u*a*b+v*b*b)%p
    def trace(x):a,b=x;return (2*a-u*b)%p
    def inverse(x):
        if not any(x):return None
        z=inv(norm(x),p);r=[w*z%p for w in conjugate(x)]
        if mul(x,r)!=[1,0]:raise ArithmeticError("field inverse certificate")
        return r
    def power(x,k):
        r=[1,0]
        while k:
            if k%2:r=mul(r,x)
            x=mul(x,x);k//=2
        return r
    product=mul(a,b);ca=conjugate(a);cb=conjugate(b);fa=power(a,p);fb=power(b,p);na=norm(a);nb=norm(b);np=norm(product)
    if ca!=fa or cb!=fb or np!=na*nb%p or mul(a,ca)!=[na,0] or mul(b,cb)!=[nb,0]:raise ArithmeticError("quadratic field certificate")
    return dict(modulus=[v,u,1],left=a,right=b,sum=[(x+y)%p for x,y in zip(a,b)],product=product,leftConjugate=ca,rightConjugate=cb,leftFrobenius=fa,rightFrobenius=fb,traces=[trace(a),trace(b)],norms=[na,nb,np],leftInverse=inverse(a),rightInverse=inverse(b))
