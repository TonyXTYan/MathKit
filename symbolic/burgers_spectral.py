"""Independent exact convolution/semidiscrete derivative and high-precision RK4 oracle."""
from fractions import Fraction as F
from pathlib import Path
import argparse,math,random
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
mp.mp.dps=80
def exact_rhs(mean,c,nu):
    c=[tuple(map(F,p)) for p in c];m=F(mean);v=F(nu);K=len(c)
    modes={0:(F(0),F(0))}
    for k,(a,b) in enumerate(c,1):modes[k]=(a,b);modes[-k]=(a,-b)
    conv=[];rhs=[]
    for k,(x,y) in enumerate(c,1):
        re=F(0);im=F(0)
        for p,(a,b) in modes.items():
            z,w=modes.get(k-p,(0,0));re+=a*z-b*w;im+=a*w+b*z
        conv.append((re,im));rhs.append((k*(m*y+im/2)-v*k*k*x,-k*(m*x+re/2)-v*k*k*y))
    E=sum(x*x+y*y for x,y in c);D=2*v*sum(k*k*(x*x+y*y) for k,(x,y) in enumerate(c,1))
    tail=sum(x*x+y*y for x,y in c[2*K//3:])/E if E else F(0)
    ED=2*sum(x*a+y*b for (x,y),(a,b) in zip(c,rhs));assert ED==-D
    return conv,rhs,E,D,tail
def mp_rhs(mean,c,nu):
    K=len(c);u=[mp.conj(x) for x in c[::-1]]+[mp.mpc(0)]+c
    # Direct bounded convolution by coefficient support, independently indexed.
    out=[]
    for k in range(1,K+1):
        z=mp.fsum(u[i]*u[k+2*K-i] for i in range(len(u)) if 0<=k+2*K-i<len(u))
        out.append(-mp.j*k*(mean*c[k-1]+z/2)-nu*k*k*c[k-1])
    return out
def rk4(mean,c,nu,dt,steps):
    m=mp.mpf(mean);v=mp.mpf(nu);h=mp.mpf(dt);c=[mp.mpc(float(x),float(y)) for x,y in c]
    def add(c,k,h):return [x+h*y for x,y in zip(c,k)]
    for _ in range(steps):
        a=mp_rhs(m,c,v);b=mp_rhs(m,add(c,a,h/2),v);d=mp_rhs(m,add(c,b,h/2),v);e=mp_rhs(m,add(c,d,h),v)
        c=[x+h*(y+2*z+2*w+t)/6 for x,y,z,w,t in zip(c,a,b,d,e)]
    return c
def power_n(k):return max(8,1<<(3*k).bit_length())
def csv(v):return ','.join(format(float(x),'.17g') for x in v)
def pairs(c):return csv(v for p in c for v in p)
def rhs_row(m,c,nu):
    k=len(c);n=power_n(k);conv,r,E,D,tail=exact_rhs(m,c,nu)
    return '|'.join(['R',repr(float(m)),str(n),repr(float(nu)),pairs(c),pairs(conv),pairs(r),csv([E,D,tail])])
def solve_row(m,c,nu,dt,steps,record):
    n=power_n(len(c));u=rk4(m,c,nu,dt,steps);p=[(x.real,x.imag) for x in u];E=mp.fsum(abs(x)**2 for x in u);D=2*mp.mpf(nu)*mp.fsum(k*k*abs(x)**2 for k,x in enumerate(u,1));tail=mp.fsum(abs(x)**2 for x in u[2*len(c)//3:])/E if E else 0
    return '|'.join(['S',repr(float(m)),str(n),repr(float(nu)),repr(float(dt)),str(steps),str(record),pairs(c),pairs(p),csv([E,D,tail])])
def cases():
    rng=random.Random(310152)
    for k in [1,2,3,5,8,12,16,32,64,128]:
        for j in range(6):
            scale=[1e-80,1e-12,.125,1.,1e-100,.5][j]
            c=[(scale*rng.randrange(-4,5),scale*rng.randrange(-4,5)) if rng.random()>.4 else (0.,0.) for _ in range(k)]
            nu=[0.,.01,1e-100,.125,1e-100,0.][j];m=[0.,.25,-1.,1e-100,1e-100,.5][j]
            yield rhs_row(m,c,nu)
    for k in [1,2,8,32,128]:
        c=[(0.,0.)]*(k-1)+[(.1,-.2)];yield rhs_row(1e-100,c,1e-100)
    for k in [1,3,8]:
        yield rhs_row(0.,[(0.,0.)]*k,0.)
    for k in [1,2,3,5,8,12]:
        for j in range(4):
            scale=[.25,.125,1e-80,.0625][j];c=[(scale*rng.randrange(-3,4),scale*rng.randrange(-3,4)) if rng.random()>.5 else (0.,0.) for _ in range(k)]
            m=[0.,.1,1.,-.3][j];nu=[0.,.05,.2,.01][j];dt=.001 if k>=8 else .004;yield solve_row(m,c,nu,dt,12,4)
    for k in [1,4,8]:
        c=[(0.,0.)]*(k-1)+[(.1,-.2)];yield solve_row(.2,c,.1,.002,20,7)
    yield solve_row(4.,[(0.,0.)],0.,.0625,5,2)
def extra_checks():
    # Independently solve continuous retained ODE by SciPy DOP853.
    c=[.2-.1j,.1+.25j,-.02+.03j];m=.1;nu=.08;K=len(c)
    def ode(t,s):
        a=s[:K]+1j*s[K:];u={0:0j}
        for k,x in enumerate(a,1):u[k]=x;u[-k]=x.conjugate()
        d=np.array([-1j*k*(m*a[k-1]+sum(x*u.get(k-p,0j) for p,x in u.items())/2)-nu*k*k*a[k-1] for k in range(1,K+1)])
        return np.r_[d.real,d.imag]
    y=np.r_[np.real(c),np.imag(c)];exact=solve_ivp(ode,(0,.2),y,rtol=2e-13,atol=2e-15,method='DOP853').y[:,-1];errors=[]
    for h,n in [(.02,10),(.01,20),(.005,40)]:
        z=rk4(m,[(v.real,v.imag) for v in c],nu,h,n);u=np.r_[[float(v.real) for v in z],[float(v.imag) for v in z]];errors.append(float(np.max(abs(u-exact))))
    assert errors[0]>10*errors[1] and errors[1]>10*errors[2]
    # Exact triad cancellation for any complex products and k+l+m=0.
    a,b,c,d,e,f,x,y=sp.symbols('a b c d e f x y',real=True);p=(a+sp.I*b)*(c+sp.I*d)*(e+sp.I*f)
    assert sp.expand(sp.im(p)*x+sp.im(p)*y+sp.im(p)*(-x-y))==0
    print('independent continuous ODE RK4 errors',errors)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--write',action='store_true');args=ap.parse_args();r=list(cases());extra_checks();groups=[];cur=[]
    for row in r:
        if cur and sum(len(v)+1 for v in cur)+len(row)>19000:groups.append(cur);cur=[]
        cur.append(row)
    if cur:groups.append(cur)
    for i,g in enumerate(groups,1):
        p=ROOT/'tests'/'fixtures'/f'burgers-spectral-{i:02}.tsv';data='\n'.join(g)+'\n'
        if args.write:p.write_text(data)
        else:assert p.read_text()==data,p
    assert len(list((ROOT/'tests'/'fixtures').glob('burgers-spectral-*.tsv')))==len(groups)
    print(len(r),'independent cases',len(groups),'fixture files; exact Fraction RHS/dealias + 80-digit direct RK4')
if __name__=='__main__':main()
