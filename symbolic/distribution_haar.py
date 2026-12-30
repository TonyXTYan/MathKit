"""Independent SymPy polynomial integrals and exact orthogonal Haar block basis."""
import pathlib,sys,random
import sympy as s
from fractions import Fraction as F
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from python.distribution_haar import *
x=s.symbols('x',real=True);rng=random.Random(114)
rows=[]
def add(op,args,want,got):
    assert list(want)==list(got),(op,args,want,got)
    rows.append((op,args,list(want)))
def rat(z):
    z=s.Rational(z);return [int(z.p),int(z.q)]
for degree in range(7):
    for order in range(7):
        for repeat in range(3):
            c=[rng.randrange(-1000,1001) for _ in range(degree+1)]
            if repeat==0:c=[1000]*(degree+1)
            den=rng.choice([1,7,16,1024]);a=rng.choice([-4*den,0,4*den,rng.randrange(-4*den,4*den+1)]);h=rng.choice([1,den])
            p=s.Poly(sum(v*x**j for j,v in enumerate(c)),x).as_expr();dp=s.diff(p,x,order);center=s.Rational(a,den);width=s.Rational(h,den)
            delta=(-1)**order*dp.subs(x,center)
            pair=(-1)**order*s.integrate(dp,(x,center-width,center+width))/(2*width)
            error=abs(pair-delta)
            sec=s.Poly(s.diff(dp,x,2),x)
            bound=width**2*sum(abs(v)*5**j[0] for j,v in sec.terms())/6
            assert error<=bound
            add('delta',[a,den,order,*c],rat(delta),polynomial_delta_pair(c,a,den,order))
            r=polynomial_box_pair(c,a,h,den,order)
            add('box',[a,h,den,order,*c],[*rat(pair),*rat(delta),*rat(error),*rat(bound)],r['pair']+r['delta']+r['error']+r['bound'])
    for repeat in range(4):
        c=[rng.randrange(-1000,1001) for _ in range(degree+1)]
        den=rng.choice([1,7,1024]);lo,a,hi=sorted(rng.sample(range(-4*den,4*den+1),3))
        l,r=rng.choice([-1000,0,1000]),rng.choice([-1000,0,1000])
        p=sum(v*x**j for j,v in enumerate(c));L,A,R=s.Rational(lo,den),s.Rational(a,den),s.Rational(hi,den)
        neg=-l*s.integrate(s.diff(p,x),(x,L,A))-r*s.integrate(s.diff(p,x),(x,A,R))
        jump=(r-l)*p.subs(x,A);boundary=l*p.subs(x,L)-r*p.subs(x,R)
        assert neg==jump+boundary
        got=polynomial_weak_jump(c,lo,a,hi,den,l,r)
        add('jump',[lo,a,hi,den,l,r,*c],[*rat(neg),*rat(jump),*rat(boundary)],got['negativeIntegral']+got['jump']+got['boundary'])
# Worst bounded coordinate/denominator/coefficients combinations stress i128 cross-products.
for order in range(7):
    c=[1000]*7;den=1024;a=4096;h=1024
    p=sum(v*x**j for j,v in enumerate(c));dp=s.diff(p,x,order)
    delta=(-1)**order*dp.subs(x,4)
    pair=(-1)**order*s.integrate(dp,(x,3,5))/2
    error=abs(pair-delta);sec=s.Poly(s.diff(dp,x,2),x)
    bound=s.Rational(sum(abs(v)*5**j[0] for j,v in sec.terms()),6)
    got=polynomial_box_pair(c,a,h,den,order)
    add('box',[a,h,den,order,*c],[*rat(pair),*rat(delta),*rat(error),*rat(bound)],got['pair']+got['delta']+got['error']+got['bound'])
# Independent direct row blocks, not recursive pair arithmetic.
def basis(n):
    out=[(0,n,0)]
    k=1
    while k<n:
        m=n//k
        out.extend((i*m,m,1) for i in range(k))
        k*=2
    return out
def analyze_direct(a):
    n=len(a)
    return [sum(a[i:i+m]) if not sign else sum(a[i:i+m//2])-sum(a[i+m//2:i+m]) for i,m,sign in basis(n)]
def synth_direct(c):
    n=len(c);out=[F(0)]*n
    for coef,(i,m,sign) in zip(c,basis(n)):
        for j in range(i,i+m):
            out[j]+=F(coef,m)*(-1 if sign and j>=i+m//2 else 1)
    assert all((n*v).denominator==1 for v in out)
    return [int(n*v) for v in out]
def energy_direct(c):
    n=len(c);return sum((n//m)*a*a for a,(_,m,_) in zip(c,basis(n)))
# Small explicit orthonormal matrix check with exact sqrt weights.
for n in (1,2,4,8,16):
    M=s.Matrix([[0 if not i<=j<i+m else (-1 if sign and j>=i+m//2 else 1)/s.sqrt(m) for j in range(n)] for i,m,sign in basis(n)])
    assert M*M.T==s.eye(n)
for n in (1,2,4,8,16,32,64,128,1024):
    for repeat in range(4 if n<1024 else 2):
        if repeat==0:a=[1000000]*n
        elif repeat==1:a=[1000000 if j%2 else -1000000 for j in range(n)]
        else:a=[rng.randrange(-1000000,1000001) for _ in range(n)]
        c=analyze_direct(a);e=n*sum(v*v for v in a);synth=synth_direct(c)
        assert synth==[n*v for v in a] and energy_direct(c)==e
        add('haar',[*a],[*c,e,*synth],[*finite_haar_analyze(a),finite_haar_energy(c),*finite_haar_synthesize(c)['valuesScaled']])
        for t in (0,1000,32000000) if n<1024 else (0,32000000):
            keep=[c[0]]+[v if v*v>=t*t*m else 0 for v,(_,m,_) in zip(c[1:],basis(n)[1:])]
            removed=sum(a!=b for a,b in zip(c,keep));loss=e-energy_direct(keep);synth2=synth_direct(keep)
            assert sum((a-b)**2 for a,b in zip(synth,synth2))==n*loss
            got=finite_haar_threshold(c,t)
            add('threshold',[t,*c],[*keep,removed,loss,*synth2],[*got['coefficients'],got['removed'],got['removedEnergy'],*finite_haar_synthesize(keep)['valuesScaled']])
# Synthesis arbitrary valid integer coefficients (not necessarily integral signal).
for n in (2,4,8,32):
    c=[rng.randrange(-min(1000000,m*1000000),min(1000000,m*1000000)+1) for _,m,_ in basis(n)]
    synth=synth_direct(c)
    add('synth',c,[n,*synth,energy_direct(c)],[finite_haar_synthesize(c)['scale'],*finite_haar_synthesize(c)['valuesScaled'],finite_haar_energy(c)])
# Coefficients at every allowed per-support cap, not necessarily arising from input samples.
n=1024;c=[m*1000000 for _,m,_ in basis(n)];synth=synth_direct(c)
add('synth',c,[n,*synth,energy_direct(c)],[finite_haar_synthesize(c)['scale'],*finite_haar_synthesize(c)['valuesScaled'],finite_haar_energy(c)])
path=pathlib.Path(__file__).resolve().parents[1]/'tests/analysis/distribution-haar-fixtures.tsv'
text=''.join(op+'\t'+','.join(map(str,args))+'\t'+','.join(map(str,want))+'\n' for op,args,want in rows)
if '--write' in sys.argv:path.write_text(text)
else:assert path.read_text()==text
print(f'{len(rows)} independent exact distribution/Haar fixtures and 5 symbolic orthonormal basis checks')
