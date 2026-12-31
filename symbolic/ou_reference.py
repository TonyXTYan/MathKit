"""Independent analytic mpmath OU/Brownian and exact seed/dyadic references."""
import sys, math, random
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
import sympy as sp
mp.mp.dps=160
P=Path(__file__).resolve().parents[1]/"tests"
rows=[]
def f(x):return repr(float(x))
def enc(a):return ",".join(f(x) for x in a)
def row(*a):rows.append("\t".join(map(str,a)))
def C(k,dt):
    h=mp.mpf(k)*mp.mpf(dt);d=mp.mpf(dt)
    if h==0:return [h,mp.mpf(1),mp.mpf(0),mp.mpf(1),mp.mpf(1),mp.mpf(0),d,d,mp.mpf(0)]
    a=mp.exp(-h);r=1-a;c=r/h;v=(1-mp.exp(-2*h))/(2*h);s=mp.sqrt(v-c*c)
    return [h,a,r,c,v,s,d*v,d*c,d*s*s]
def step(x,k,t,s,dt,z,b):
    x,t,s,z,b=map(mp.mpf,(x,t,s,z,b));h,a,r,c,v,sd,*_=C(k,dt);rt=mp.sqrt(dt);d=rt*z;i=rt*(c*z+sd*b)
    return [d,i,a*x+r*t+s*i,x+h*(t-x)+s*d]
def tr(d,b):
    p=[mp.mpf(0)]
    for v in d:p.append(p[-1]+v)
    c=[mp.fsum(d[i:i+b]) for i in range(0,len(d),b)]
    return [d,p,[mp.fsum(v*v for v in d)],c,p[::b],[mp.fsum(v*v for v in c)]]
def path(x,k,t,s,dt,z,bs,b):
    x,t,s=map(mp.mpf,(x,t,s));h,a,r,*_=C(k,dt);hc,ac,rc,*_=C(k,mp.mpf(dt)*b)
    d=[];ii=[];e=[x];m=[x]
    for v,w in zip(z,bs):
        dw,i,xx,_=step(0,k,0,0,dt,v,w);d.append(dw);ii.append(i);e.append(a*e[-1]+r*t+s*i);m.append(m[-1]+h*(t-m[-1])+s*dw)
    brown=tr(d,b);ci=[];ce=[x];cm=[x]
    for j in range(0,len(ii),b):
        i=mp.fsum(a**(b-1-l)*ii[j+l] for l in range(b));ci.append(i);ce.append(ac*ce[-1]+rc*t+s*i);cm.append(cm[-1]+hc*(t-cm[-1])+s*brown[3][j//b])
    return [*brown,ii,e,m,ci,ce,cm]
def draws(seed,n):
    vals=[]
    for _ in range(n):
        seed=(1664525*seed+1013904223)%2**32;p=mp.mpf(2*seed+1)/2**33;vals.append(mp.sqrt(2)*mp.erfinv(2*p-1))
    return vals,seed
r=random.Random(153)
cases=[(0.,0.),(0.,1.),(1.,0.),(2.**-40,2.**-20),(2.**-40,1.),(2.**-20,2.**-20),(1.,2.**-20),(.1,.1),(.5,1.),(math.nextafter(1.,0),1.),(1.,1.),(math.nextafter(1.,2),1.),(2.,1.),(16.,1.),(64.,1.),(1.,64.)]
cases += [(2**r.uniform(-40,6),2**r.uniform(-20,0)) for _ in range(36)]
for k,dt in cases:row("C",f(k),f(dt),enc(C(k,dt)))
for x,k,t,s,dt in [(0.,2.**-40,0.,1.,2.**-20),(1e6,1.,0.,.5,64.),(2.,0.,3.,.5,1.),(1e6,2.**-40,-1e6,0.,2.**-20),(2.,1.,3.,0.,0.),(-1e6,2.**-20,1e6,1000.,.01)]+[(r.uniform(-5,5),r.uniform(0,4),r.uniform(-5,5),r.uniform(0,2),r.uniform(.01,1)) for _ in range(20)]:
    _,a,r0,_,_,_,v,_,_=C(k,dt);row("M",*[f(i) for i in (x,k,t,s,dt)],f(a*mp.mpf(x)+r0*mp.mpf(t)),f(mp.mpf(s)**2*v))
for x,k,t,s,dt,z,b in [(0.,2.**-40,0.,1.,2.**-20,0.,1.),(0.,2.**-40,0.,1.,2.**-20,1.,1.),(1e6,1.,0.,0.,64.,0.,0.),(2.,0.,3.,.5,1.,1.,-1.),(2.,1.,3.,.5,.1,0.,1.),(2.,1.,3.,.5,0.,8.,-8.),(0.,1.,0.,0.,1.,1.,-1.)]+[(r.uniform(-5,5),r.uniform(.1,4),r.uniform(-5,5),r.uniform(.1,2),r.uniform(.01,1),r.uniform(-3,3),r.uniform(-3,3)) for _ in range(28)]:
    row("S",*[f(i) for i in (x,k,t,s,dt,z,b)],enc(step(x,k,t,s,dt,z,b)))
for n,b,dt in [(4,2,1.),(8,4,.125),(16,4,0.),(16,8,2.**-20),(32,32,.03125)]+[(16,b,.0625) for b in [1,2,4,8,16]]:
    z=[r.randrange(-1024,1025)/1024 for _ in range(n)];d=[mp.sqrt(dt)*mp.mpf(v) for v in z];row("B",enc(z),f(dt),b,*map(enc,tr(d,b)))
for seed,n,dt,b in [(42,8,.125,2),(0,16,.25,4),(2**32-1,4,0.,4)]:
    z,s=draws(seed,n);row("R",seed,n,f(dt),b,s,enc(z),*map(enc,tr([mp.sqrt(dt)*v for v in z],b)))
for idx in range(22):
    n=[4,8,16][idx%3];b=[1,2,4][idx%3];k=[0,2.**-40,.1,1.,4.][idx%5];dt=[2.**-20,.0625,.25][idx%3];x=r.uniform(-2,2);t=r.uniform(-2,2);s=[0,.1,1.][idx%3]
    z=[r.uniform(-2,2) for _ in range(n)];bs=[r.uniform(-2,2) for _ in range(n)]
    row("P",*[f(i) for i in (x,k,t,s,dt)],b,enc(z),enc(bs),*map(enc,path(x,k,t,s,dt,z,bs,b)))
for seed,n,b,dt in [(42,8,4,.125),(0,16,1,.0625),(2**32-1,4,2,0.)]:
    vals,fin=draws(seed,2*n);z=vals[::2];bs=vals[1::2];x=2.;k=1.;t=3.;s=.5
    row("T",*[f(i) for i in (x,k,t,s,dt)],seed,n,b,fin,enc(z),enc(bs),*map(enc,path(x,k,t,s,dt,z,bs,b)))
def stats(xs):
    n=len(xs);m=mp.fsum(xs)/n;q=[x*x for x in xs];qm=mp.fsum(q)/n
    if n==1:return m,mp.sqrt(qm),None,None,None
    v=mp.fsum((x-m)**2 for x in xs)/(n-1);qv=mp.fsum((x-qm)**2 for x in q)/(n-1)
    return m,mp.sqrt(qm),mp.sqrt(v/n),v,None if qm==0 else mp.sqrt(qv/n)/(2*mp.sqrt(qm))
def opt(v):return "null" if v is None else f(v)
for x,k,t,s,dt,seed,n,reps,blocks in [(2.,1.,3.,.5,1/32,42,32,32,[1,2,4,8]),(1.,0.,0.,.25,.125,1,8,8,[1,2,4]),(0.,1.,0.,0.,.25,0,4,4,[1,2]),(2.,1.,3.,.5,.25,0,4,1,[1,4])]:
    errors=[[] for _ in blocks];ex=[];ss=seed
    for _ in range(reps):
        vals,ss=draws(ss,2*n);z=vals[::2];bs=vals[1::2]
        for j,b in enumerate(blocks):
            p=path(x,k,t,s,dt,z,bs,b);ee=p[-5][-1];em=p[-1][-1]
            if j==0:ex.append(ee)
            errors[j].append(em-ee)
    m,_,se,var,_=stats(ex);_,a,r0,_,_,_,v,_,_=C(k,mp.mpf(dt)*n);target=[a*mp.mpf(x)+r0*mp.mpf(t),mp.mpf(s)**2*v,m,var,se]
    lev=[]
    for b,e in zip(blocks,errors):
        err,rmse,weak,_,rse=stats(e);lev.extend([b,b*dt,rmse,err,weak,rse])
    row("E",*[f(i) for i in (x,k,t,s,dt)],seed,n,",".join(map(str,blocks)),reps,ss,",".join(map(opt,target)),",".join(map(opt,lev)))
for drift,sigma,kind in [(.5,1.,"ito"),(-1.,.5,"stratonovich"),(0.,0.,"ito"),(.5*1.1**2,1.1,"ito"),(2.**-40,.1,"stratonovich")]:
    d=mp.mpf(drift);c=mp.mpf(sigma)**2/2;row("G",f(drift),f(sigma),kind,enc([d if kind=="ito" else d+c,d if kind=="stratonovich" else d-c,c]))
# Exact analytic covariance/positive series and OU composition identities.
h=sp.symbols("h",positive=True);c=(1-sp.exp(-h))/h;v=(1-sp.exp(-2*h))/(2*h)
assert sp.simplify(((v-c*c)-sp.exp(-h)*(h*sp.sinh(h)-2*(sp.cosh(h)-1))/h**2).rewrite(sp.exp))==0
assert sp.series((h*sp.sinh(h)-2*(sp.cosh(h)-1))/h**2,h,0,8)==h**2/12+h**4/180+h**6/6720+sp.Order(h**8,h)
a,b,d=sp.symbols("a b d",real=True);assert sp.expand(a*a*d+b*d-(a*a+b)*d)==0
x,t,a,b,i,j,s=sp.symbols("x t a b i j s")
assert sp.expand(b*(a*x+(1-a)*t+s*i)+(1-b)*t+s*j-(a*b*x+(1-a*b)*t+s*(b*i+j)))==0
header="# independent analytic mpmath 160 digit OU/Brownian, exact seed recurrence and reference coupling\n"
parts=[];chunk=header
for z in rows:
    if len(chunk)+len(z)+1>20000 and chunk!=header:parts.append(chunk);chunk=header
    chunk+=z+"\n"
parts.append(chunk)
for i,content in enumerate(parts,1):
    p=P/f"ou-reference-fixtures-{i}.tsv"
    if "--write" in sys.argv:p.write_text(content)
    else:assert p.read_text()==content,p
assert len(list(P.glob("ou-reference-fixtures-*.tsv")))==len(parts)
print("Verified",len(rows),"fixtures in",len(parts),"parts + four symbolic identities")
