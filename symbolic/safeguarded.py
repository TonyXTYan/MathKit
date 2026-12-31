"""Independent exact stored interpolation, high-precision roots/quadrature."""
import argparse,math,pathlib,random,sys
from fractions import Fraction as F
import mpmath as mp
import sympy as sp
from scipy.optimize import brentq
from scipy.integrate import quad
ROOT=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from python.safeguarded import root_bracket,barycentric_interpolate,piecewise_linear,adaptive_simpson
mp.mp.dps=100
def lagrange(xs,ys,t):
    xs=list(map(F,xs));ys=list(map(F,ys));t=F(t)
    p=F(0)
    for i,(x,y) in enumerate(zip(xs,ys)):
        w=F(1)
        for j,z in enumerate(xs):
            if i!=j:w*= (t-z)/(x-z)
        p+=w*y
    return p
def lin(xs,ys,t):
    x,y=zip(*sorted(zip(map(F,xs),map(F,ys))));t=F(t)
    for i,z in enumerate(x):
        if z==t:return y[i]
        if z>t:return ((z-t)*y[i-1]+(t-x[i-1])*y[i])/(z-x[i-1])
    raise ValueError
def rootfn(k):
    return [(lambda x:x*x-2,lambda x:2*x,lambda x:x*x-2),
            (lambda x:math.cos(x)-x,lambda x:-math.sin(x)-1,lambda x:mp.cos(x)-x),
            (lambda x:x*x*x-7,lambda x:3*x*x,lambda x:x**3-7),
            (lambda x:math.exp(x)-3,lambda x:math.exp(x),lambda x:mp.exp(x)-3),
            (lambda x:x-0.125,lambda x:1.,lambda x:x-mp.mpf('0.125'))][k]
def quadfn(k):
    return [(lambda x:x**4,lambda x:x**4),(lambda x:x**5,lambda x:x**5),(math.sin,mp.sin),(math.exp,mp.exp),
            (lambda x:1/(1+x*x),lambda x:1/(1+x*x)),(lambda x:math.sin(4*math.pi*x)**2,lambda x:mp.sin(4*mp.pi*x)**2)][k]
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--write',action='store_true');args=ap.parse_args();rng=random.Random(148)
    rows=[];root_count=0;quad_count=0;interp_count=0;worst=0;worstq=0
    methods=['bisection','newton','secant']
    for k,(lo,hi) in enumerate([(0.,2.),(0.,1.),(0.,3.),(0.,2.),(-1.,1.)]):
        f,d,g=rootfn(k);ref=float(mp.findroot(g,(lo,hi)));assert abs(ref-brentq(f,lo,hi))<1e-11
        for j,method in enumerate(methods):
            r=root_bracket(f,lo,hi,method,d,1e-12,0.,128)
            assert r['status'] in ('sampledZero','widthReached') and r['lo']-2e-15<=ref<=r['hi']+2e-15
            assert abs(r['estimate']-ref)<=2e-12
            rows.append('|'.join(['R',str(k),','.join(map(str,[lo,hi,j])),str(ref)]));root_count+=1
    def add(kind,x,y,t):
        nonlocal interp_count,worst
        f,oracle=(barycentric_interpolate,lagrange) if kind=='B' else (piecewise_linear,lin)
        ref=float(oracle(x,y,t))
        try:r=f(x,y,t)
        except ValueError:
            return False
        err=abs(r['value']-ref)/max(1e-290,abs(ref))
        assert err<2e-9,(kind,x,y,t,ref,r,err)
        worst=max(worst,err)
        rows.append('|'.join([kind,','.join(map(str,x)),','.join(map(str,y)),str(t),str(ref)]));interp_count+=1
        return True
    # severe cancellation, permutations/signs, adjacent large offsets
    for shift,span in [(0.,4.),(1e16,8.),(-1e16,8.)]:
        x=[shift,shift+span];t=shift+.75*span;y=[1e100,-3.333333333333333e99]
        for xx,yy in [(x,y),(x[::-1],y[::-1]),(x,[-u for u in y]),(x[::-1],[-u for u in y[::-1]])]:
            for k in ('B','L'):assert add(k,xx,yy,t)
    for _ in range(80):
        a=rng.uniform(-10,10);b=a+rng.uniform(.1,10);t=a+(b-a)*rng.uniform(.1,.9)
        y0=(10.**rng.uniform(-70,90))*(-1 if rng.random()<.5 else 1);y1=-y0*(b-t)/(t-a)
        for k in ('B','L'):assert add(k,[a,b],[y0,y1],t)
    for _ in range(42):
        n=rng.randint(3,8);xs=sorted(rng.sample(range(-15,16),n));ys=[float(1+x*x*.01) for x in xs];t=rng.uniform(xs[0],xs[-1])
        assert add('B',xs,ys,t);assert add('L',xs,ys,t)
    for k in ('B','L'):
        assert add(k,[0.,1.],[-1.,1.],.5)
        assert add(k,[1e16,1e16+2,1e16+4],[0.,1.,4.],1e16+2)
        assert add(k,[0.,1.,2.],[0.,0.,0.],.75)
    for k,a,b in [(0,0.,1.),(1,-1.,2.),(2,0.,math.pi),(3,-2.,2.),(4,-3.,3.),(5,0.,1.)]:
        f,g=quadfn(k);ref=float(mp.quad(g,[mp.mpf(a),mp.mpf(b)]));assert abs(ref-quad(f,a,b,epsabs=1e-12)[0])<1e-10
        for lo,hi,sign in [(a,b,1),(b,a,-1)]:
            r=adaptive_simpson(f,lo,hi,1e-9,8193,20,1)
            assert r['status']=='estimatedConverged' and r['estimatedError']<=1e-9
            err=abs(r['value']-sign*ref);assert err<2e-9,(k,r['value'],ref,err)
            assert r['evaluations']==4*r['acceptedPanels']+1
            worstq=max(worstq,err)
            rows.append('|'.join(['Q',str(k),','.join(map(str,[lo,hi])),str(sign*ref)]));quad_count+=1
    x=sp.symbols('x');alias=(x*(1-x)*(x-sp.Rational(1,4))*(x-sp.Rational(1,2))*(x-sp.Rational(3,4)))**2
    alias_integral=sp.integrate(alias,(x,0,1));assert alias_integral>0
    blind=adaptive_simpson(lambda x:math.sin(4*math.pi*x)**2,0,1,1e-9,8193,20,0)
    resolved=adaptive_simpson(lambda x:math.sin(4*math.pi*x)**2,0,1,1e-9,8193,20,1)
    assert blind['status']=='estimatedConverged' and abs(blind['value'])<1e-20 and abs(resolved['value']-.5)<2e-9
    content='\n'.join(rows)+'\n';p=ROOT/'tests/fixtures-safeguarded.txt'
    if args.write:p.write_text(content)
    else:assert p.read_text()==content
    print(f'{root_count} mpmath/scipy bracket cases, {interp_count} exact Fraction interpolation cases (worst relative {worst:.3g}), {quad_count} independent quadrature cases (worst abs {worstq:.3g}); exact alias integral {alias_integral}, sampled false convergence reproduced')
if __name__=='__main__':main()
