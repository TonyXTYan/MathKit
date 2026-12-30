"""Independent exact symbolic/golden references for sampled spectra and lock-in."""
from pathlib import Path
import sympy as s

Q=s.Rational
ROOT=Path(__file__).resolve().parents[1]
def fmt(v):
    if isinstance(v,str):return v
    return format(float(s.N(v,50)),'.17g')
def line(kind,args,expected):
    return '|'.join((kind,','.join(map(fmt,args)),','.join(map(fmt,expected))))

def spectrum(kind,fs,l,samples):
    n=len(samples)
    w=[s.S.One if kind=="rectangular" or n==1 else s.sin(s.pi*j/n)**2 for j in range(n)]
    total=s.simplify(sum(w)); x=[a*b for a,b in zip(samples,w)]
    values=[total/n,sum(v*v for v in x)/n]
    for k in range(l//2+1):
        re=s.simplify(sum(v*s.cos(2*s.pi*k*j/l) for j,v in enumerate(x))/l)
        im=s.simplify(-sum(v*s.sin(2*s.pi*k*j/l) for j,v in enumerate(x))/l)
        factor=1 if k==0 or (l%2==0 and k==l//2) else 2
        values.extend([Q(k,l)*fs,re,im,factor*s.sqrt(re*re+im*im)*l/total,factor*(re*re+im*im)*l/n])
    return line("spectrum",[kind,fs,l,*samples],values)

def filter_fixture(a,initial,samples):
    # Explicit finite convolution, independent of the recursive implementation.
    lp=[(1-a)**(j+1)*initial+a*sum((1-a)**(j-k)*samples[k] for k in range(j+1)) for j in range(len(samples))]
    hp=[x-a*sum((1-a)**(j-k)*samples[k] for k in range(j+1)) for j,x in enumerate(samples)]
    return line("filter",[a,initial,*samples],lp+hp)

def response(a,f):
    z=1-(1-a)*s.exp(-2*s.pi*s.I*f)
    h=a/z
    re=s.re(h).expand(complex=True); im=s.im(h).expand(complex=True)
    # Independent convergent squared impulse series, closed form.
    gain=s.simplify(a**2/(1-(1-a)**2))
    return line("response",[a,f],[re,im,1-re,-im,gain])

def lock_in(f,ph,a,samples):
    n=len(samples)
    mx=[2*x*s.cos(2*s.pi*f*j+ph) for j,x in enumerate(samples)]
    my=[-2*x*s.sin(2*s.pi*f*j+ph) for j,x in enumerate(samples)]
    def q(x,y):return [x,y,s.sqrt(x*x+y*y)]
    out=mx+my
    for j in range(n):
        out+=q(a*sum((1-a)**(j-k)*mx[k] for k in range(j+1)),
               a*sum((1-a)**(j-k)*my[k] for k in range(j+1)))
    out+=q(sum(mx)/n,sum(my)/n)
    return line("lockin",[f,ph,a,*samples],out)

def corpus():
    cases=[]
    for kind,fs,l,x in [
        ("rectangular",8,1,[3]),("hann",8,1,[3]),("hann",8,2,[3,5]),
        ("rectangular",8,4,[1,0,-1,0]),("rectangular",8,4,[1,-1,1,-1]),
        ("rectangular",8,3,[1,2,3]),("hann",12,7,[0,1,-1,2,1,3,0]),
        ("rectangular",8,8,[1,0,-1,0]),("hann",8,8,[1,0,-1,0]),
        ("hann",8,8,[s.cos(2*s.pi*j/8)*2 for j in range(8)]),
        ("rectangular",12,12,[s.cos(2*s.pi*Q(3,2)*j/12) for j in range(12)]),
        ("hann",12,12,[s.cos(2*s.pi*Q(3,2)*j/12) for j in range(12)]),
        ("rectangular",8,5,[0,0,0,0,0])]:
        cases.append(spectrum(kind,fs,l,x))
    for a,initial,x in [(Q(1,4),0,[1,0,0,0,0]),(Q(1,2),2,[1,1,1,1]),
                        (s.S.One,9,[3,-2,1]),(Q(1,1000000000000),0,[1,2,3]),
                        (Q(3,5),-2,[3,-4,0,2,-3])]:
        cases.append(filter_fixture(a,initial,x))
    for a,f in [(Q(1,4),0),(Q(1,4),Q(1,2)),(Q(1,4),Q(1,4)),(Q(1,4),-Q(1,4)),
                (s.S.One,Q(2,7)),(Q(1,10**12),Q(1,10**12)),(Q(1,2),Q(1,8))]:
        cases.append(response(a,f))
    for f,fs in [(7,8),(-7,8),(12,8),(-4,8),(4,8),(8,8),(0,1),(Q(3,2),Q(1,2)),(2**30,1)]:
        r=f-s.floor(f/fs)*fs if isinstance(f,s.Basic) or isinstance(fs,s.Basic) else f%fs
        if 2*r>fs:r-=fs
        cases.append(line("alias",[f,fs],[r]))
    for f,ph,a,x in [(Q(1,4),0,Q(1,4),[2,0,-2,0,2,0,-2,0]),
                     (Q(1,4),0,Q(1,2),[0,-2,0,2,0,-2,0,2]),
                     (Q(1,4),s.pi/4,Q(1,3),[2*s.cos(s.pi*j/2+s.pi/2) for j in range(8)]),
                     (Q(1,8),0,Q(1,4),[s.cos(2*s.pi*Q(1,4)*j) for j in range(8)]),
                     (0,0,Q(1,2),[1,1,1]),(Q(1,2),0,s.S.One,[1,-1,1,-1]),
                     (Q(1,3),0,Q(1,2),[0,0,0])]:
        cases.append(lock_in(f,ph,a,x))
    return "\n".join(cases)+"\n"

def adverse_scales():
    x=Q(*float(1e100).as_integer_ratio())
    a=Q(*float(1-2**-53).as_integer_ratio());p=1-a
    assert x-a*x==p*x
    assert x*(Q(1,2)**128)==x-x*(1-Q(1,2)**128)
    small=Q(*float(1e-12).as_integer_ratio())
    assert -(1-small)*small*x == -small*(1-small)*x
    h=1-a/(1-(1-a)*s.exp(-s.pi*s.I))
    assert s.simplify(h-2*p/(1+p))==0
    eighth=1-a/(1-p*s.exp(-s.pi*s.I/4))
    assert abs(float(s.N(s.re(eighth),80))/3.25176795283269e-17-1)<1e-14
    # A 400-digit direct complex response resolves high-pass cancellation at
    # minute frequency; its real part remains a normal binary64 value.
    import mpmath as mp
    with mp.workdps(400):
        aa=mp.mpf(1e-12);ff=mp.mpf(1e-162)
        h=aa/(1-(1-aa)*mp.exp(-2j*mp.pi*ff))
        high=1-h;t=(1-aa)*2*mp.pi*ff/aa
        approx=t*t+(2*(1-aa)*mp.pi*ff/aa)*(mp.pi*ff)
        assert abs(high.real/approx-1)<mp.mpf('1e-14')
        assert abs(high.imag/t-1)<mp.mpf('1e-14')
        assert abs(h.imag/(-t)-1)<mp.mpf('1e-14')
        aa=mp.mpf(.2);ff=mp.mpf(.5-2**-54)
        h=aa/(1-(1-aa)*mp.exp(-2j*mp.pi*ff))
        expected=aa*(1-aa)*2*mp.pi*mp.mpf(2**-54)/(2-aa)**2
        assert abs((-h.imag)/expected-1)<mp.mpf('1e-14')
        # Direct 400-digit evaluation with exact stored binary64 f proves
        # the nonzero residual in the near-cardinal sample regressions.
        f=Q(*float(1/12).as_integer_ratio());delta=Q(1,2**56)
        assert 3*f==Q(1,4)-delta
        m=mp.mpf(float(1/12));d=mp.mpf(2)**-56
        assert 3*m==mp.mpf(1)/4-d
        for sign in (-1,1):
            for j,part,expected in (
                (3,"x",2*mp.mpf(1e100)*mp.sin(2*mp.pi*d)),
                (6,"y",-sign*2*mp.mpf(1e100)*mp.sin(2*mp.pi*2*d)),
                (9,"x",-2*mp.mpf(1e100)*mp.sin(2*mp.pi*3*d)),
                (12,"y",sign*2*mp.mpf(1e100)*mp.sin(2*mp.pi*4*d))):
                theta=2*mp.pi*sign*m*j
                got=2*mp.mpf(1e100)*(mp.cos(theta) if part=="x" else -mp.sin(theta))
                assert abs(got/expected-1)<mp.mpf("1e-100")
            theta=2*mp.pi*sign*(m+d)*3
            expected=-2*mp.mpf(1e100)*mp.sin(2*mp.pi*2*d)
            assert abs(2*mp.mpf(1e100)*mp.cos(theta)/expected-1)<mp.mpf("1e-100")
    samples=[x,1,-x]
    assert sum(samples)/Q(3)==Q(1,3)
    for l in (3,8):
        c=sum(samples)/Q(l)
        assert c*Q(l,3)==Q(1,3) and c*c*Q(l,3)==Q(1,3*l)
    assert sum(2*v for v in samples)/Q(3)==Q(2,3)
    q=[x,0,-1,0,-x,0,0,0]
    assert sum(2*v*s.cos(s.pi*j/2) for j,v in enumerate(q))/8==Q(1,4)
    assert sum(-2*v*s.sin(s.pi*j/2) for j,v in enumerate(q))/8==0
    tiny=Q(*float(1e-150).as_integer_ratio())
    assert float(tiny*tiny)>0 and abs(float(tiny*tiny)/1e-300-1)<1e-14


def main():
    adverse_scales()
    output=corpus()
    assert (ROOT/"tests/analysis/signal-fixtures.txt").read_text()==output
    print(f"SymPy: {len(output.splitlines())} independent reference cases")

if __name__=="__main__":main()
