"""Bounded exact planar Hamiltonian certificates."""
from math import sqrt,log

def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi: raise ValueError("bounded integer")
    return x

def poly(x):
    if not isinstance(x,(list,tuple)) or len(x)>15: raise ValueError("polynomial size")
    r={}
    for term in x:
        if not isinstance(term,(list,tuple)) or len(term)!=3: raise ValueError("shape")
        q,p,c=term
        q=integer(q,0,4); p=integer(p,0,4); c=integer(c,-16,16)
        if q+p>4: raise ValueError("degree")
        r[q,p]=r.get((q,p),0)+c
    return r

def planar_poisson_bracket(f,g):
    a,b=poly(f),poly(g); h={}
    for (q,p),c in a.items():
        for (u,v),d in b.items():
            coef=c*d*(q*v-p*u)
            if coef:
                key=q+u-1,p+v-1; h[key]=h.get(key,0)+coef
    return [[q,p,c] for (q,p),c in sorted(h.items(),reverse=True) if c]

def canonical_shear_orbit(q,p,k,steps):
    q=integer(q,-4,4);p=integer(p,-4,4);k=integer(k,-2,2);steps=integer(steps,0,8)
    def bounded(x):return integer(x,-1000000,1000000)
    a,b,c,d=1,0,0,1;rows=[[q,p,a,b,c,d,2,1]]
    for _ in range(steps):
        t=2*k*q;oq,op=q,p
        p=bounded(p+k*q*q);q=bounded(q+p)
        a,b,c,d=map(bounded,((1+t)*a+c,(1+t)*b+d,t*a+c,t*b+d))
        det=a*d-b*c;tr=a*a+b*b+c*c+d*d
        if det!=1 or q-p!=oq or p-k*(q-p)**2!=op:raise ArithmeticError("canonical certificate")
        rows.append([q,p,a,b,c,d,tr,det])
    tr=rows[-1][6];sigma=sqrt((tr+sqrt((tr-2)*(tr+2)))/2)
    return {"rows":rows,"finiteTimeLogStretch":log(sigma)/steps if steps else None}

def harmonic_step_certificate(q,p,steps):
    q=integer(q,-4,4);p=integer(p,-4,4);steps=integer(steps,0,4)
    vq, vp, vd,eq,ep,ed=q,p,1,q,p,1
    shadow=15*q*q+16*p*p;energy=q*q+p*p
    def row(q,p,d):return [q,p,d,q*q+p*p,2*d*d,15*q*q+16*p*p]
    verlet=[row(q,p,1)];euler=[row(q,p,1)]
    for i in range(1,steps+1):
        vq,vp=28*vq+16*vp,-15*vq+28*vp;vd*=32
        eq,ep=2*eq+ep,-eq+2*ep;ed*=2
        v,e=row(vq,vp,vd),row(eq,ep,ed)
        if v[5]!=shadow*vd*vd or e[3]!=energy*5**i:raise ArithmeticError("energy certificate")
        verlet.append(v);euler.append(e)
    return {"verlet":verlet,"euler":euler}
