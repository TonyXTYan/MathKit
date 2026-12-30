"""Independent symbolic unilateral pairs, high-precision reference arithmetic,
and direct O(N²) Volterra quadrature. Floating inputs use exact binary values."""
from pathlib import Path
import sys,math
import sympy as sp
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
mp.mp.dps=260
t=sp.Symbol('t',nonnegative=True)
s=sp.Symbol('s')
def rat(f):return sp.Rational(float(f))
def m(f):return mp.mpf(float(f)) # exact binary double to mp
def fmt(z):return format(float(z),'.17g')
def csv(xs):return ','.join(fmt(z) for z in xs)
def assert_pairs():
    for a,k in [(-2,0),(0,1),(3,2),(-1,4),(0,8)]:
        F,roc,cond=sp.laplace_transform(t**k*sp.exp(a*t),t,s)
        assert sp.simplify(F-sp.factorial(k)/(s-a)**(k+1))==0 and roc==a and cond
    for a,v in [(-2,3),(0,2),(1,-1)]:
        for fun,expected in [(sp.cos,(s-a)/((s-a)**2+v*v)),(sp.sin,v/((s-a)**2+v*v))]:
            F,roc,cond=sp.laplace_transform(sp.exp(a*t)*fun(v*t),t,s)
            assert sp.simplify(F-expected)==0 and roc==a and cond
    u=sp.Symbol('u',nonnegative=True);T=sp.Symbol('T',positive=True)
    for a,b in [(-2,1),(1,1),(0,-1)]:
        C=sp.integrate(sp.exp(a*(T-u)+b*u),(u,0,T))
        ref=T*sp.exp(a*T) if a==b else (sp.exp(b*T)-sp.exp(a*T))/(b-a)
        assert sp.simplify(C-ref)==0
        assert sp.simplify(sp.diff(ref,T)-a*ref-sp.exp(b*T))==0
def conv(a,b,t):
    if t<=0:return mp.mpf(0)
    if a==b:return t*mp.exp(a*t)
    return (mp.exp(b*t)-mp.exp(a*t))/(b-a)
def build():
    assert_pairs()
    rows=[]
    def row(k,a,expected):rows.append('\t'.join([k,csv(a),expected]))
    pairs=[(-2,0,1,0),(-1,1,2,3),(0,2,3,-4),(2,8,3,2),(0,8,1e-12,0),
           (1,3,1+1e-10,1e-11),(-50,0,-49,1000),(50,8,1000,-1000),
           (0,7,1e-12,1e-12),(-2,0,1,3),(-2,0,1,-3),(0,8,1e-8,-2e-8),
           (50,0,50+1e-12,0)]
    for a,k,sigma,w in pairs:
        z=rat(sigma)-rat(a)+sp.I*rat(w);v=sp.factorial(k)/z**(k+1)
        re,im=v.expand(complex=True).as_real_imag()
        row('poly',[a,k,sigma,w],csv([re.evalf(100),im.evalf(100)]))
    osc=[(-2,3,1,2),(0,-3,1,3),(0,0,1,5),(1,0,1+1e-14,0),
         (0,1e-16,1,-2),(0,1e-10,1e-12,0),(0,4,1e-12,4),
         (0,4,1e-12,-4),(-50,50,-49,999),(50,-50,1000,999),(0,1,1,1)]
    for kind in ['cos','sin']:
        for a,v,sigma,w in osc:
            if v==0 and kind=='cos' and sigma-a<1e-12 and w==0:continue
            z=rat(sigma)-rat(a)+sp.I*rat(w);f=rat(v)
            val=z/(z*z+f*f) if kind=='cos' else f/(z*z+f*f)
            re,im=val.expand(complex=True).as_real_imag()
            row(kind,[a,v,sigma,w],csv([re.evalf(100),im.evalf(100)]))
    for a,T,tau in [(0,0,0),(1,-1,0),(-2,3,-1),(50,10,0),(-50,10,0),(3,-10,10),(0,1,1),(20,1,1-1e-12)]:
        dt=m(T)-m(tau);val=mp.exp(m(a)*dt) if dt>=0 else mp.mpf(0)
        row('green',[a,T,tau],csv([val,abs(val)]))
    cvs=[(1,1,2),(-2,1,3),(0,0,0),(1,-1,-1),(1,1+1e-12,10),
         (-20,-20+1e-10,10),(50,-50,10),(-50,-50,10),(-50,-49.999999,10),
         (0,1e-5,10), (0,1.000000001e-5,10),(0,1e-6,10),(0,1e-4,1),
         (0,1.0001e-4,1),(-50,50,1e-12),(0,0,1e-300),(30,30,2)]
    for a,b,T in cvs:
        va,vb,vt=map(m,(a,b,T));v=conv(va,vb,vt)
        if 0<T<=3 and abs(a-b)*T<50 and abs(a)*T<100:
            q=mp.quad(lambda u:mp.exp(va*(vt-u)+vb*u),[0,vt])
            assert mp.almosteq(q,v,rel_eps=mp.mpf('1e-200'))
        row('conv',[a,b,T],csv([v,abs(v)]))
    for a,b,y0,T in [(-1,0,0,1),(1,1,2,2),(0,0,-1,1),(-5,2,1,3),
                     (50,-50,1e6,10),(-50,-50,-10,10),(0,1,1,0),(1,1+1e-12,0,3)]:
        aa,bb,y,tt=map(m,(a,b,y0,T));v0=y*mp.exp(aa*tt);cv=conv(aa,bb,tt)
        row('ode',[a,b,y0,T],csv([v0+cv,abs(v0)+abs(cv)]))
    vs=[(-1,0,.5,1),(1,2,-.5,2),(1,1,-1,10),(20,20,-20,10),(20,20,-19.999,10),
        (0,0,-20,10),(-20,-20,-20,10),(20,20,20,10),(-20,20,3,10),
        (1,2,1,2),(1,2,1-1e-12,10),(2,1,0,2),(2,1,3,0),
        (3,3,1e-12,10),(0,1,-2,1),(.25,.25,-.5,3)]
    for a,b,l,T in vs:
        aa,bb,ll,tt=map(m,(a,b,l,T));c=aa+ll
        cv=conv(c,bb,tt);expected=mp.exp(bb*tt)+ll*cv
        # Independent high precision analytic form (the direct one has ample precision).
        if b==a:assert mp.almosteq(expected,mp.exp(c*tt),rel_eps=mp.mpf('1e-80'))
        # Tolerance uses magnitudes of the cancellation-reduced branch, not huge unrelated terms.
        scale=(abs(mp.exp(c*tt))+abs((bb-aa)*cv)) if bb>c else abs(mp.exp(bb*tt))+abs(ll*cv)
        row('volterra',[a,b,l,T],csv([expected,scale]))
    for a,b,l,T,N in [(-1,0,.5,1,1),(-1,0,.5,1,8),(-1,0,.5,1,64),
                     (1,2,-.5,2,16),(-1,0,-10,2,2),(1,1,0,1,8),
                     (0,0,-1,1,16),(0,1,2,2,32),(2,3,-1,1,32),
                     (-20,20,20,1,16),(0,0,0,1e-10,4),(0,0,-1,1,1),
                     (-1,1,2,1,128)]:
        aa,bb,ll,tt=map(m,(a,b,l,T));h=tt/N;r=mp.exp(aa*h);q=r*(1+ll*h)
        ts=[];ys=[];zs=[]
        for i in range(N+1):
            ti=i*h;z=h*mp.fsum(mp.exp(aa*(ti-ts[j]))*ys[j] for j in range(i))
            ts.append(ti);zs.append(z);ys.append(mp.exp(bb*ti)+ll*z)
        row('grid',[a,b,l,T,N],';'.join([csv([h,q]),'1' if abs(q)<1 else '0',csv(ts),csv(ys),csv(zs)]))
    return '\n'.join(rows)+'\n',len(rows)
if __name__=='__main__':
    data,n=build();path=ROOT/'tests/laplace-response.tsv'
    if sys.argv[1:]==['--write-fixtures']:path.write_text(data)
    else:assert path.read_text()==data
    print(n,'independent symbolic/high-precision transform and response cases')
