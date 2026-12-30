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

def main():
    output=corpus()
    assert (ROOT/"tests/analysis/signal-fixtures.txt").read_text()==output
    print(f"SymPy: {len(output.splitlines())} independent reference cases")

if __name__=="__main__":main()
