"""Independent high-precision exponential/reference matrix and exact stencil oracle."""
import pathlib,sys,math,random
from fractions import Fraction as F
import mpmath as mp
import sympy as sy
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from python.ode_pde_reference import *
mp.mp.dps=100
rows=[]
def add(op,args,want,tol,actual):
    assert len(want)==len(actual)==len(tol)
    for a,b,e in zip(actual,want,tol):
        assert math.isfinite(a) and abs(a-b)<=e,(op,args,a,b,e)
    rows.append([op,args,want,tol])
def tol_ref(want,scale):
    return [max(math.ulp(0.),2e-11*abs(float(v)),2e-14*float(s)) for v,s in zip(want,scale)]
for x in (0.,math.ulp(0.),1e-300,1e-12,.1,.5,.9,math.nextafter(1.,0.),1.):
    for r,t in ((0.,32.),(16.,0.),(16.,32.),(-16.,32.),(.3,3.),(-.8,7.)):
        X,R,T=map(mp.mpf,(x,r,t))
        y= X*mp.exp(R*T)/(1-X+X*mp.exp(R*T))
        want=[float(y)]
        add('logistic',[x,r,t],want,[max(math.ulp(0.),2e-12*abs(want[0]))],[logistic_reference(x,r,t)])
osc=[]
for o,g in ((1.,0.),(2.,1.),(1.,1.),(1.,math.nextafter(1.,0.)),(1.,math.nextafter(1.,2.)),(1.,2.),(2**-20,16.),(2**-20,0.),(16.,16.),(16.,15.9)):
    for t in (0.,1e-12,.03125,1.,32.):
        for x,v in ((1.,0.),(.25,-.75),(0.,1.)):
            osc.append((x,v,o,g,t))
# A representable fast eigenmode: roots -1, -4, omega=2, gamma=2.5.
osc.extend([(1.,-4.,2.,2.5,t) for t in (1.,8.,32.)])
for x,v,o,g,t in osc:
    X,V,O,G,T=map(mp.mpf,(x,v,o,g,t))
    A=mp.matrix([[0,1],[-O*O,-2*G]])
    M=mp.expm(T*A)
    y=M*mp.matrix([X,V])
    if O==G:
        y=mp.matrix([mp.exp(-G*T)*(X+(V+G*X)*T),mp.exp(-G*T)*(V-(G*V+G*G*X)*T)])
    if (x,v,o,g)==(1.,-4.,2.,2.5):
        y=mp.matrix([mp.exp(-4*T),-4*mp.exp(-4*T)])
        scale=[abs(y[i]) for i in range(2)]
    else:
        scale=[abs(M[i,0]*X)+abs(M[i,1]*V) for i in range(2)]
    add('oscillator',[x,v,o,g,t],list(map(float,y)),tol_ref(y,scale),damped_oscillator_reference(x,v,o,g,t))
# Exact logistic differential equation and exact oscillator ODE characteristic.
t,r,x0=sy.symbols('t r x0',real=True)
y=x0*sy.exp(r*t)/(1-x0+x0*sy.exp(r*t))
assert sy.simplify(sy.diff(y,t)-r*y*(1-y))==0
z,g,o=sy.symbols('z g o')
assert sy.expand((z+g)**2-(g*g-o*o))==z*z+2*g*z+o*o
rng=random.Random(271)
for n in (3,4,7,13):
    for c in (-1.,-.375,0.,.25,1.,math.nextafter(1.,0.)):
        p=[rng.randrange(-12,13)/4 for _ in range(n)]
        q=F(c);a=abs(q)
        want=[float((1-a)*F(p[i])+a*F(p[(i+(-1 if q>=0 else 1))%n])) for i in range(n)]
        assert sum((1-a)*F(p[i])+a*F(p[(i+(-1 if q>=0 else 1))%n]) for i in range(n))==sum(map(F,p))
        add('transport',[c,*p],want,[1e-14]*n,upwind_transport(p,c))
for n in (3,4,7,13):
    for b in ('fixed','periodic'):
        for c in (0.,.5,1.,math.nextafter(1.,0.)):
            p=[rng.randrange(-12,13)/4 for _ in range(n)]
            old=[rng.randrange(-8,9)/4 for _ in range(n)]
            if b=='fixed':p[0]=p[-1]=old[0]=old[-1]=0.
            s=F(c)**2
            for starting in (True,False):
                want=[]
                for i in range(n):
                    delta=F(p[(i-1)%n])-2*F(p[i])+F(p[(i+1)%n])
                    z=F(p[i])+F(old[i])+s*delta/2 if starting else 2*F(p[i])-F(old[i])+s*delta
                    want.append(float(0 if b=='fixed' and i in (0,n-1) else z))
                op='start' if starting else 'wave'
                add(op,[0 if b=='fixed' else 1,c,n,*old,*p],want,[2e-14]*n,wave_start(p,old,c,b) if starting else wave_step(old,p,c,b))
for r,c in ((3,3),(3,5),(5,3),(5,7),(8,8)):
    for repeat in range(5):
        p=[rng.randrange(-12,13)/4 for _ in range(r*c)]
        w=list(map(F,p));res=F(0)
        for i in range(1,r-1):
            for j in range(1,c-1):
                k=i*c+j
                w[k]=sum(F(p[k+d]) for d in (-1,1,-c,c))/4;res=max(res,abs(w[k]-F(p[k])))
        vals,res0=laplace_jacobi(p,r,c)
        add('laplace',[r,c,*p],[*map(float,w),float(res)],[1e-14]*(r*c+1),[*vals,res0])
# Adversarial cancellation and subnormal preservation.
tiny=math.ulp(0.)
p=[tiny]*3
add('transport',[.5,*p],p,[0.]*3,upwind_transport(p,.5))
add('wave',[1,1.,3,*p,*p],p,[0.]*3,wave_step(p,p,1.,'periodic'))
add('start',[1,.5,3,*([0.]*3),*p],p,[0.]*3,wave_start(p,[0.]*3,.5,'periodic'))
p=[tiny]*9
a,r=laplace_jacobi(p,3,3);add('laplace',[3,3,*p],[*p,0.],[0.]*10,[*a,r])
p=[0.,1e100,0.,1.,0.,-1e100,0.,1.,0.]
want=p[:];want[4]=.5
a,r=laplace_jacobi(p,3,3);add('laplace',[3,3,*p],[*want,.5],[0.]*10,[*a,r])
p=[1e100,1.,-1e100];old=[0.,1.,0.]
want=[float(F(p[(i-1)%3])+F(p[(i+1)%3])-F(old[i])) for i in range(3)]
add('wave',[1,1.,3,*old,*p],want,[0.]*3,wave_step(old,p,1.,'periodic'))
# Exact consistency and refinement examples, separate from random fixture parity.
for r,c in ((3,3),(5,7),(16,12)):
    p=[float(i*i-j*j+2*i*j+3) for i in range(r) for j in range(c)]
    assert laplace_jacobi(p,r,c)==(p,0.)
for n in (8,16,32,64):
    p=[float(mp.sin(2*mp.pi*i/n)) for i in range(n)]
    assert upwind_transport(p,1.)==p[-1:]+p[:-1]
    c=.5;old=wave_start(p,[0.]*n,c,'periodic')
    gain=1-2*c*c*math.sin(math.pi/n)**2
    assert max(abs(a-gain*b) for a,b in zip(old,p))<1e-14
# Compare translated sinusoidal transport and continuum wave at fixed t on refined grids.
errors=[];wave_errors=[]
for n in (32,64,128,256):
    p=[math.sin(2*math.pi*i/n) for i in range(n)]
    a=p[:];c=.5;steps=n//2
    for _ in range(steps):a=upwind_transport(a,c)
    want=[math.sin(2*math.pi*(i/n-.25)) for i in range(n)]
    errors.append(max(abs(a-b) for a,b in zip(a,want)))
    old=p[:];cur=wave_start(p,[0.]*n,c,'periodic')
    for _ in range(1,steps):old,cur=cur,wave_step(old,cur,c,'periodic')
    want=[math.cos(math.pi/2)*v for v in p]
    wave_errors.append(max(abs(a-b) for a,b in zip(cur,want)))
assert all(1.8<a/b<2.2 for a,b in zip(errors,errors[1:])),errors
assert all(3.9<a/b<4.1 for a,b in zip(wave_errors,wave_errors[1:])),wave_errors
# Strict cancelled stored-input cases: no large-component absolute tolerance.
mp.mp.dps=600
strict_osc=[]
for x in (1e49,-1e49):
    v=-9*x
    for w in (v,math.nextafter(v,-math.inf),math.nextafter(v,math.inf)):
        strict_osc.append((x,w,3.,5.,32.))
    for g in (math.nextafter(1.,0.),1.,math.nextafter(1.,2.)):
        strict_osc.append((x,-3*x,1.,g,.5))
    strict_osc.append((x,-(3+math.sqrt(5))*x,2.,3.,32.))
for x in (2.**150,-2.**150):
    strict_osc.append((x,-27*x,9.,15.,28.)) # exp(-756) alone underflows
strict_osc.extend([(1.,-9.,3.,5.,32.),(1.,-2.,1.,1.,1.),(2.**-1022,-27*2.**-1022,9.,15.,1.4)])
for x,v,o,g,t in strict_osc:
    X,V,O,G,T=map(mp.mpf,(x,v,o,g,t))
    if O==G:
        e=mp.exp(-G*T);want=[e*(X+(V+G*X)*T),e*(V-(G*V+O*O*X)*T)]
    elif O>G:
        q=mp.sqrt((O-G)*(O+G));e=mp.exp(-G*T);C=mp.cos(q*T);S=mp.sin(q*T)/q
        want=[e*(X*C+(V+G*X)*S),e*(V*C-(G*V+O*O*X)*S)]
    else:
        q=mp.sqrt((G-O)*(G+O));u=-O*O/(G+q);w=-G-q
        a=(V-w*X)/(2*q);b=(u*X-V)/(2*q);A=a*mp.exp(u*T);B=b*mp.exp(w*T)
        want=[A+B,u*A+w*B]
    want=list(map(float,want));tol=[max(math.ulp(0.),3e-12*abs(v)) for v in want]
    add('oscillator',[x,v,o,g,t],want,tol,damped_oscillator_reference(x,v,o,g,t))
for c in (math.nextafter(.5,0.),math.nextafter(.5,1.),-math.nextafter(.5,0.),-math.nextafter(.5,1.)):
    p=[-1e100,1e100,-1e100];q=F(c);a=abs(q)
    want=[float((1-a)*F(p[i])+a*F(p[(i+(-1 if q>=0 else 1))%3])) for i in range(3)]
    add('transport',[c,*p],want,[max(math.ulp(0.),3e-14*abs(v)) for v in want],upwind_transport(p,c))
for c in (1e-10,2.**-510,math.nextafter(1.,0.)):
    for mag in (1.,1e50):
        p=[0.,mag,0.];sq=F(c)**2
        for starting in (True,False):
            old=[0.,-mag if starting else 2*mag,0.];ref=[0.,float(-sq*F(mag)*(1 if starting else 2)),0.]
            op='start' if starting else 'wave'
            add(op,[0,c,3,*old,*p],ref,[max(math.ulp(0.),3e-14*abs(v)) for v in ref],wave_start(p,old,c) if starting else wave_step(old,p,c))
# Machine endpoint immediately below one must not be classified as equilibrium.
x=math.nextafter(1.,0.);X,R,T=map(mp.mpf,(x,-16.,32.))
want=float(X*mp.exp(R*T)/(1-X+X*mp.exp(R*T)))
add('logistic',[x,-16.,32.],[want],[3e-12*want],[logistic_reference(x,-16.,32.)])
path=pathlib.Path(__file__).resolve().parents[1]/'tests/numerical-analysis/ode-pde-fixtures.tsv'
text=''.join(op+'\t'+'\t'.join(','.join(str(x) for x in col) for col in (args,want,tol))+'\n' for op,args,want,tol in rows)
if '--write' in sys.argv:path.write_text(text)
else:assert path.read_text()==text
print(f'{len(rows)} high-precision/exact fixture cases; transport refinement {errors}; wave refinement {wave_errors}')
