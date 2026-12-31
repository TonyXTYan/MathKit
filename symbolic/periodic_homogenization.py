"""Independent exact piecewise polynomial reference and stationary-extremum bound.
Default read-only fixtures, --write regenerates.
"""
from pathlib import Path
from fractions import Fraction as F
from random import Random
import sympy as S
import sys
D=Path(__file__).resolve().parents[1]/'tests'
def q(x):x=F(x);return f'{x.numerator}/{x.denominator}'
def csv(v):return ','.join(map(str,v))
def qs(v):return ','.join(map(q,v))
def fixture(w,a,N,left,right,f):
    W=sum(w);layers=[];x=F(0)
    for j in range(N):
        for k,(width,conductivity) in enumerate(zip(w,a)):
            y=x+F(width,W*N);layers.append((x,y,F(1,conductivity),j,k));x=y
    assert x==1
    rb=sum((y-x)*v for x,y,v,_,_ in layers)
    mm=sum((y*y-x*x)*v/2 for x,y,v,_,_ in layers)
    aeff=1/rb;Q=(right-left+f*mm)/rb;Qe=aeff*(right-left)+F(f,2);contrast=max(v for _,_,v,_,_ in layers)-min(v for _,_,v,_,_ in layers)
    bound=(abs(Q)+3*abs(f))*contrast/N;fb=abs(f)*contrast/(N*rb)
    assert abs(Q-Qe)<=fb
    samples=[];segments=[];u=F(left);R=F(0);trueMax=F(0)
    def eval_sample(x,l,v,u0,R0):
        u=u0+v*(Q*(x-l)-F(f,2)*(x*x-l*l));ue=F(left)+(right-left)*x+F(f,2)*rb*x*(1-x)
        return [x,u,ue,u-ue,Q-f*x,R0+v*(x-l)-rb*x]
    samples.append(eval_sample(F(0),F(0),layers[0][2],u,R))
    for l,r,v,j,k in layers:
        start=len(samples)-1
        for x in [(l+r)/2,r]:samples.append(eval_sample(x,l,v,u,R))
        # Exact critical points of the error quadratic within each physical layer.
        candidates=[l,r];d=f*(rb-v);c=Q*v-Qe*rb
        if d and l< -c/d <r:candidates.append(-c/d)
        trueMax=max(trueMax,*[abs(eval_sample(x,l,v,u,R)[3]) for x in candidates])
        segments.append((j,k,start,len(samples)-1,a[k],v*(Q-f*l),v*(Q-f*r),F(0)))
        u=samples[-1][1];R+=v*(r-l)
    assert u==right and R==rb and trueMax<=bound
    # Exact symbolic antiderivative identity independent of sampled recurrence.
    z=S.Symbol('z')
    assert S.diff(S.Rational(Q.numerator,Q.denominator)*z-f*z*z/2,z)==S.Rational(Q.numerator,Q.denominator)-f*z
    maxerr=max(abs(p[3]) for p in samples)
    summary=qs([aeff,rb,mm,contrast,Q,Qe,Q-Qe,fb,bound,maxerr])
    si=sorted(set([0,1,len(samples)//4,len(samples)//2,len(samples)-2,len(samples)-1]));gi=sorted(set([0,len(segments)//2,len(segments)-1]))
    sampledata=';'.join(str(i)+':'+qs(samples[i]) for i in si)
    segdata=';'.join(str(i)+':'+csv(segments[i][:5])+','+qs(segments[i][5:]) for i in gi)
    return '|'.join([csv(w),csv(a),str(N),str(left),str(right),str(f),summary,str(len(samples)),str(len(segments)),sampledata,segdata])
def cases():
    rng=Random(173);rows=[]
    for i in range(72):
        k=2+i%2;w=[rng.randint(1,16) for _ in range(k)];a=[rng.randint(1,64) for _ in range(k)];N=rng.choice([1,2,3,4,8,16,32,64]);l=rng.randint(-1000,1000);r=rng.randint(-1000,1000);f=rng.randint(-1000,1000)
        if i%7==0:a=[64]*k
        if i%7==1:f=0
        if i%7==2:w=[16]*k;a=[1,64]+([63] if k==3 else []);N=64;l=-1000;r=1000;f=-1000
        if i%7==3:l=r=f=0
        rows.append(fixture(w,a,N,l,r,f))
    return rows
if __name__=='__main__':
 rows=cases()
 for i in range(0,len(rows),24):
    p=D/f'periodic-homogenization-{i//24+1}.txt';s='\n'.join(rows[i:i+24])+'\n'
    if '--write' in sys.argv:p.write_text(s)
    else:assert p.read_text()==s,p
 print(f'{len(rows)} independent exact piecewise solutions and stationary-extremum bounds')
