"""Independent exact Gaussian shift / alternate-ray winding and HP polygon phase oracle."""
from pathlib import Path
import random,sys,math
import sympy as sp
import mpmath as mp
mp.mp.dps=100
Z=sp.Symbol('z')
def winding(v,p):
    w=0
    for a,b in zip(v,v[1:]+v[:1]):
        dx,dy=b[0]-a[0],b[1]-a[1];x,y=p[0]-a[0],p[1]-a[1]
        c=dx*y-dy*x
        if c==0 and x*(p[0]-b[0])+y*(p[1]-b[1])<=0:raise ValueError("on contour")
        # Rotate by +90°, hence vertical-original downward ray instead of parent horizontal.
        if a[0]<=p[0]<b[0] and c>0:w+=1
        elif b[0]<=p[0]<a[0] and c<0:w-=1
    h=mp.fsum(mp.arg(mp.mpc(b[0]-p[0],b[1]-p[1])/mp.mpc(a[0]-p[0],a[1]-p[1])) for a,b in zip(v,v[1:]+v[:1]))/(2*mp.pi)
    assert abs(h-w)<mp.mpf('1e-90'),(v,p,w,h)
    return w
def pt(p):return ','.join(map(str,p))
def pts(v):return ';'.join(pt(p) for p in v) or '-'
def fs(v):return ';'.join(pt(p)+','+str(m) for p,m in v) or '-'
def gauss(z):return int(sp.re(z)),int(sp.im(z))
def cauchy(v,coeff,a,k):
    prefix='|'.join(['C',pts(v),pts(coeff),pt(a),str(k)])
    try:w=winding(v,a)
    except ValueError:return prefix+'|ERR'
    aa=a[0]+sp.I*a[1]
    f=sum((p[0]+sp.I*p[1])*Z**j for j,p in enumerate(coeff))
    # Symbolic shifted polynomial, independently derived derivatives.
    q=sp.Poly(sp.expand(f.subs(Z,Z+aa)),Z)
    shifted=[gauss(q.nth(j)) for j in range(len(coeff))]
    c=gauss(q.nth(k));der=gauss(sp.diff(f,Z,k).subs(Z,aa));assert der==tuple(x*math.factorial(k) for x in c)
    normalized=tuple(x*w for x in c)
    return '|'.join([prefix,str(w),pts(shifted),pt(c),pt(der),pt(normalized)])
def argument(v,z,p):
    prefix='|'.join(['A',pts(v),fs(z),fs(p)])
    groups={}
    for terms,i in [(z,0),(p,1)]:
        for q,m in terms:groups.setdefault(q,[0,0])[i]+=m
    rows=[];zw=pw=0
    for q,(zm,pm) in sorted(groups.items()):
        net=zm-pm;rem=False;w=None
        try:
            x=winding(v,q)
            if net:w=x
        except ValueError:
            if net:return prefix+'|ERR'
            rem=True
        if net>0:zw+=net*w
        elif net<0:pw-=net*w
        rows.append(','.join(map(str,[*q,zm,pm,min(zm,pm),net,'-' if w is None else w,int(rem)])))
    return '|'.join([prefix,pt((zw,pw,zw-pw)),';'.join(rows) or '-'])
def mono(v,sheet):
    prefix='|'.join(['M',pts(v),str(sheet)])
    try:w=winding(v,(0,0))
    except ValueError:return prefix+'|ERR'
    z=[mp.mpc(*p) for p in v]
    phases=[mp.arg(z[0])+2*mp.pi*sheet]
    deltas=[]
    for a,b in zip(z,z[1:]+z[:1]):
        d=mp.arg(b/a);deltas.append(d);phases.append(phases[-1]+d)
    assert abs(phases[-1]-(phases[0]+2*mp.pi*w))<mp.mpf('1e-90')
    return '|'.join([prefix,pt((w,sheet+w,1 if w%2==0 else -1)),','.join(repr(float(x)) for x in deltas),','.join(repr(float(x)) for x in phases)])
def cases():
    rng=random.Random(185)
    square=[(8,0),(0,8),(-8,0),(0,-8)]
    for v in [square,square[::-1],square*2,square[::-1]*2,square*64,[(1,1),(-2,1),(1,1)],[(1,0),(-1,0)],[(10**6,1),(-10**6,0),(-10**6,-1)],[(0,0),(1,1)],[(8,0),(8,0),(0,8),(-8,0),(0,-8)]]:
        yield mono(v,0);yield mono(v,-3)
        yield cauchy(v,[(1,1),(2,3),(1,0)],(0,0),1)
        yield argument(v,[((0,0),3),((8,0),1)],[((0,0),1),((8,0),1)])
    v=[(100,0),(0,100),(-100,0),(0,-100)]
    for k in range(9):
        yield cauchy(v,[(10**6,-10**6)]*9,(32,-32),k)
    yield argument(square,[((8,0),16)],[((8,0),16)])
    yield argument(square,[((8,0),16)],[((8,0),15)])
    yield argument(square,[((0,0),16)]*32,[])
    yield argument(square,[],[])
    for _ in range(85):
        v=[(rng.randint(-40,40),rng.randint(-40,40)) for _ in range(rng.randint(2,12))]
        coeff=[(rng.randint(-1000000,1000000),rng.randint(-1000000,1000000)) for _ in range(rng.randint(1,9))]
        center=(rng.randint(-32,32),rng.randint(-32,32));k=rng.randint(0,8)
        yield cauchy(v,coeff,center,k)
        z=[((rng.randint(-12,12),rng.randint(-12,12)),rng.randint(1,16)) for _ in range(rng.randint(0,5))]
        p=[((rng.randint(-12,12),rng.randint(-12,12)),rng.randint(1,16)) for _ in range(rng.randint(0,5))]
        if z and rng.random()<.4:p.append(z[0])
        yield argument(v,z,p);yield mono(v,rng.randint(-32,32))
if __name__=='__main__':
    target=Path(__file__).resolve().parents[1]/'tests/fixtures/complex-theorems.txt';data='\n'.join(cases())+'\n'
    if '--write' in sys.argv:target.write_text(data)
    else:assert target.read_text()==data
    print(f'{len(data.splitlines())} independent exact SymPy / alternate ray / 100-digit continuation fixtures')
