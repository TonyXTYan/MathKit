"""Independent exact symbolic and high-precision reference fixtures; read-only by default."""
import math,random,sys
from pathlib import Path
import mpmath as mp
import sympy as sp
mp.mp.dps=380
def s(x):
    if x is None:return "-"
    return repr(float(x))
def line(k,inputs,outputs):
    return "|".join([k,",".join(map(str,inputs)),",".join(s(x) for x in outputs)])
def refs():
    rng=random.Random(183)
    for f in ('sin','cos','exp'):
        for a,b in [(-1.,1.),(0.,0.),(1.,math.nextafter(1.,2.)),(-32.053442346937864,-13.20388642539883),(-8.,8.),(-40.,40.),(40.,-40.),(1e-140,2e-140),(-1e-140,1e-140)]+[(rng.uniform(-40,40),rng.uniform(-40,40)) for _ in range(35)]:
            aa,bb=mp.mpf(a),mp.mpf(b)
            v=mp.cos(aa)-mp.cos(bb) if f=='sin' else mp.sin(bb)-mp.sin(aa) if f=='cos' else mp.exp(bb)-mp.exp(aa)
            yield line('I',[f,a,b],[v])
    for l,R0,R1,r0,r1 in [(2.,1.,2.,.5,1.),(0.,1.,1.,1.,1.),(1e90,1e90,1e90,math.nextafter(1e90,0),1e90),(1e-90,1e-90,1e-90,0.,0.)]+[(rng.uniform(.1,10),R0:=rng.uniform(.1,10),R1:=rng.uniform(.1,10),rng.random()*R0,rng.random()*R1) for _ in range(40)]:
        L,A,B,C,D=map(mp.mpf,(l,R0,R1,r0,r1))
        q=(A*A+A*B+B*B-C*C-C*D-D*D)/3
        yield line('V',[l,R0,R1,r0,r1],[q,L*mp.pi*q])
    for p,R in [(1.,1.),(1.,1e12),(math.nextafter(1.,2.),10.),(math.nextafter(1.,0.),10.),(16.,1e12),(-16.,1e12),(16.,math.nextafter(1.,2.)),(2.,1.)]+[(rng.uniform(-16,16),10**rng.uniform(0,12)) for _ in range(45)]:
        pp,rr=mp.mpf(p),mp.mpf(R);d=1-pp
        v=mp.log(rr) if d==0 else (rr**d-1)/d
        yield line('P',[p,R],[v,1/(pp-1) if pp>1 else None,rr**d/(pp-1) if pp>1 else None])
    for f in ('sin','cos','exp'):
        for x,n in [(0.,0),(0.,64),(-8.,64),(8.,64),(math.pi,23),(math.pi,13),(1e-140,64),(1e-140,1)]+[(rng.uniform(-8,8),rng.randrange(65)) for _ in range(50)]:
            xx=mp.mpf(x);terms=[]
            for k in range(n+1):
                c=1 if f=='exp' else (0 if k%2==0 else 1 if k%4==1 else -1) if f=='sin' else (0 if k%2 else 1 if k%4==0 else -1)
                terms.append(c*xx**k/mp.factorial(k))
            v=mp.fsum(terms);bound=abs(xx)**(n+1)/mp.factorial(n+1)*(mp.exp(max(0,xx)) if f=='exp' else 1)
            exact=getattr(mp,f)(xx)
            assert abs(v-exact)<=bound+mp.mpf('1e-375')
            lb=mp.log(bound) if bound else None
            yield line('T',[f,x,n],[v,lb,exact])
    for n in [1,2,3,4,16,63,64,100,4096]+[rng.randrange(1,4097) for _ in range(12)]:
        v=mp.fsum((-1)**k/mp.mpf(k+1) for k in range(n))
        exact=mp.log(2);assert abs(exact-v)<=mp.mpf(1)/(n+1)
        yield line('H',[n],[v,exact,mp.mpf(1)/(n+1),-1 if n%2 else 1])
    for r,n in [(0.,1),(1.,128),(-1.,128),(-1.,127),(math.nextafter(-1.,0.),128),(math.nextafter(-1.,-2.),128),(math.nextafter(1.,0.),128),(math.nextafter(1.,2.),128),(1e-100,128),(-1e-100,127)]+[(rng.uniform(-2,2),rng.randrange(1,129)) for _ in range(45)]:
        rr=mp.mpf(r);v=mp.fsum(rr**k for k in range(n));cv=abs(rr)<1
        tail=rr**n/(1-rr) if cv else None
        lr=mp.log(abs(tail)) if tail else None
        out=tail if tail is not None and (not tail or abs(tail)>=mp.mpf(2)**-1022) else None
        yield line('G',[r,n],[v,1/(1-rr) if cv else None,out,lr])
    for x in [0.,1e-140,-1e-140,.001,-.001,1.,-2.,.04]+[rng.uniform(-2,2) for _ in range(30)]:
        xx=mp.mpf(x);l=-1/(xx*xx) if x else None
        val=0 if x==0 else None if l<mp.log(mp.mpf(2)**-1022) else mp.exp(l)
        yield line('F',[x],[val,l,1 if x else 0])
def symbolic():
    a,b,c,d,t=sp.symbols('a b c d t')
    R=(1-t)*a+t*b;r=(1-t)*c+t*d
    mean=sp.integrate(R**2-r**2,(t,0,1))
    assert sp.expand(mean-((a*a+a*b+b*b-c*c-c*d-d*d)/3))==0
    assert sp.expand(mean-((a-c)*(a+c)+((a-c)*(b+d)+(b-d)*(a+c))/2+(b-d)*(b+d))/3)==0
    p,z=sp.symbols('p z',positive=True)
    assert sp.simplify(sp.diff(z**(1-p)/(1-p),z)-z**(-p))==0
    for f in (sp.sin,sp.cos,sp.exp):
        for n in range(9):
            poly=sp.series(f(t),t,0,n+1).removeO()
            for k in range(n+1):
                expected=sp.diff(f(t),t,k).subs(t,0)/sp.factorial(k)
                assert sp.expand(poly).coeff(t,k)==expected
if __name__=='__main__':
    symbolic();target=Path(__file__).resolve().parents[1]/'tests/fixtures/elementary-calculus.txt'
    data='\n'.join(refs())+'\n'
    if '--write' in sys.argv:target.write_text(data)
    else:assert target.read_text()==data
    print(f"{len(data.splitlines())} independent 380-digit references and exact SymPy identities")
