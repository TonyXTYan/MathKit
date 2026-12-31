"""Independent 100-digit embedding formulas and symbolic metric identities."""
import math,random,sys
from pathlib import Path
import mpmath as mp
import sympy as sp
mp.mp.dps=100
PI=math.pi
def sc(x):
    # Exact cardinal-angle tokens are public input convention.
    if x==0:return mp.mpf(0),mp.mpf(1)
    if abs(x)==PI/2:return mp.mpf(1 if x>0 else -1),mp.mpf(0)
    if abs(x)==PI:return mp.mpf(0),mp.mpf(-1)
    if abs(x)==2*PI:return mp.mpf(0),mp.mpf(1)
    return mp.sin(mp.mpf(x)),mp.cos(mp.mpf(x))
def ref(mode,r,q,lon,heading,arc,beta):
    sl,cl=sc(q) if mode=='s' else (mp.sinh(mp.mpf(q)),mp.cosh(mp.mpf(q)))
    sp_,cp=sc(lon);sh,ch=sc(heading);sb,cb=sc(beta)
    if mode=='s':
        p0=mp.matrix([cl*cp,cl*sp_,sl]);n=mp.matrix([-sl*cp,-sl*sp_,cl]);e=mp.matrix([-sp_,cp,0]);sa,ca=sc(arc);sigma=1
    else:
        p0=mp.matrix([cl,sl*cp,sl*sp_]);n=mp.matrix([sl,cl*cp,cl*sp_]);e=mp.matrix([0,-sp_,cp]);sa,ca=mp.sinh(mp.mpf(arc)),mp.cosh(mp.mpf(arc));sigma=-1
    h0=ch*n+sh*e;w=-sh*n+ch*e;v0=cb*h0+sb*w
    # Direct analytic embedding; independent of stable half-angle implementation.
    p=ca*p0+sa*h0;h=-sigma*sa*p0+ca*h0;v=cb*h+sb*w
    B=mp.diag([sigma,1,1])
    dot=lambda a,b:(a.T*B*b)[0]
    for a,b,value in [(p,p,sigma),(h,h,1),(w,w,1),(p,h,0),(p,w,0),(h,w,0),(p,v,0),(v,v,1),(v,h,cb),(v,w,sb)]:
        assert abs(dot(a,b)-value)<mp.mpf('1e-85')
    return [float(x) for a in (p0,h0,v0,p,h,w,v) for x in a]
def generate():
    rng=random.Random(177);cases=[]
    for mode in ('s','h'):
        for i in range(100):
            q=rng.uniform(-PI/2,PI/2) if mode=='s' else rng.uniform(0,4)
            arc=rng.uniform(-2*PI,2*PI) if mode=='s' else rng.uniform(-min(4,5-q),min(4,5-q))
            cases.append((mode,10**rng.uniform(-50,50),q,*[rng.uniform(-PI,PI) for _ in range(2)],arc,rng.uniform(-PI,PI)))
    for lat in [0.,PI/2,-PI/2,math.nextafter(PI/2,0),math.nextafter(-PI/2,0)]:
        for arc in [0.,PI/2,-PI/2,PI,-PI,2*PI,-2*PI]:
            cases.append(('s',2.,lat,PI/2,PI/2,arc,-PI/2))
    for rho in [0.,.5,2.,2.5]:
        for heading in [0.,PI,-PI,math.nextafter(PI,0),math.nextafter(-PI,0),1e-12,1e-100,PI/2]:
            for arc in [-rho,rho,0.]:
                cases.append(('h',1.,rho,PI/2,heading,arc,.4))
    rows=[]
    for mode,*args in cases:
        vals=ref(mode,*args)
        rows.append('|'.join([mode,','.join(map(repr,args)),','.join(map(repr,vals))]))
    return '\n'.join(rows)+'\n'
def symbolic():
    sig,c,t=sp.symbols('sig c t',real=True)
    B=sp.diag(sig,1,1);P=sp.Matrix([c,t,0]);H=sp.Matrix([-sig*t,c,0]);W=sp.Matrix([0,0,1])
    for expr in [(P.T*B*P)[0]-sig,(H.T*B*H)[0]-1,(P.T*B*H)[0],(P.T*B*W)[0],(H.T*B*W)[0]]:
        assert sp.reduced(sp.expand(expr),[c*c+sig*t*t-1,sig*sig-1],c,t,sig)[1]==0
if __name__=='__main__':
    symbolic();p=Path(__file__).resolve().parents[1]/'tests/fixtures/constant-curvature-geodesics.tsv';data=generate()
    if '--write' in sys.argv:p.write_text(data)
    else:assert p.read_text()==data
    print(f'{len(data.splitlines())} independent 100-digit embeddings and five symbolic identities')
