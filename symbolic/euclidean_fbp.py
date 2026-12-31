"""Independent analytic disks, NumPy FFT/FBP, high precision direct DFT."""
import math,random,sys
from pathlib import Path
import numpy as np
import mpmath as mp
import sympy as sp
mp.mp.dps=100
def csv(xs):return ','.join(repr(float(v)) for v in np.asarray(xs).ravel())
def geometry(d,m,h,span):
    ts=(np.arange(d)-(d-1)/2)*(2*h/d);thetas=(np.arange(m)+.5)*(span/m)
    cs=np.cos(thetas);ss=np.sin(thetas)
    if span==math.pi and m%2:cs[m//2]=0;ss[m//2]=1
    return ts,thetas,cs,ss
def analytic(ds,d,m,h,span):
    ts,_,cs,ss=geometry(d,m,h,span)
    # Independent vectorized analytic chord from sqrt(r²-offset²).
    result=np.zeros((m,d))
    for cx,cy,r,a in ds:
        offset=ts[None,:]-cx*cs[:,None]-cy*ss[:,None]
        result+=2*a*np.sqrt(np.maximum(0,r*r-offset*offset))
    return result
def reference_filter(row,h,kind,pad):
    n=len(row);p=n*pad;spacing=2*h/n
    freq=np.fft.fftfreq(p,d=spacing);weights=np.abs(freq)
    if kind=='hann':weights*=.5*(1+np.cos(2*np.pi*np.minimum(np.arange(p),p-np.arange(p))/p));weights[p//2]=0
    data=np.zeros(p);data[:n]=row;filtered=np.fft.ifft(np.fft.fft(data)*weights).real[:n]
    return filtered,weights
def direct_filter(row,h,kind,pad):
    n=len(row);p=n*pad;spacing=mp.mpf(h)*2/n;z=[mp.mpf(float(x)) for x in row]+[mp.mpf(0)]*(p-n)
    spec=[sum(z[j]*mp.exp(-2j*mp.pi*k*j/p) for j in range(p))/p for k in range(p)]
    weights=[mp.mpf(min(k,p-k))/(p*spacing)*(1 if kind=='ramp' else (1+mp.cos(2*mp.pi*min(k,p-k)/p))/2) for k in range(p)]
    return np.array([float(mp.re(sum(spec[k]*weights[k]*mp.exp(2j*mp.pi*k*j/p) for k in range(p)))) for j in range(n)])
def ref_fbp(rows,h,n,extent,span,kind,pad):
    d=len(rows[0]);m=len(rows);ts,_,cs,ss=geometry(d,m,h,span);filtered=np.array([reference_filter(row,h,kind,pad)[0] for row in rows]);grid=(np.arange(n)-(n-1)/2)*(2*extent/n);xx,yy=np.meshgrid(grid,grid)
    image=np.zeros((n,n))
    for q,c,s in zip(filtered,cs,ss):image+=np.interp((xx*c+yy*s).ravel(),ts,q).reshape(n,n)*(span/m)
    return filtered,image
def generate():
    rng=random.Random(179);rows=[];direct_count=0
    for i in range(18):
        d=rng.choice([8,16,32,64]);m=rng.randint(2,11);h=rng.choice([.01,1.,10.]);span=rng.choice([math.pi,math.pi/2,1.1]);ds=[]
        for _ in range(rng.randint(1,3)):
            ds.append([rng.uniform(-.2,.2)*h,rng.uniform(-.2,.2)*h,rng.uniform(.05,.3)*h,rng.uniform(-2,2)])
        p=analytic(ds,d,m,h,span)
        rows.append('|'.join(['d',str(d),str(m),repr(h),repr(span),';'.join(csv(q) for q in ds),csv(p)]))
    for i in range(24):
        d=rng.choice([8,16,32,64]);h=rng.choice([.01,1.,10.]);kind=rng.choice(['ramp','hann']);pad=rng.choice([2,4]);scale=rng.choice([1.,1e-50,1e50]);row=[rng.uniform(-1,1)*scale for _ in range(d)]
        a,w=reference_filter(row,h,kind,pad)
        if d*pad<=64 and direct_count<10:
            b=direct_filter(row,h,kind,pad);assert np.max(abs(a-b))<=2e-12*max(np.max(abs(b)),1e-300);direct_count+=1
        rows.append('|'.join(['f',csv(row),repr(h),kind,str(pad),csv(a),csv(w)]))
    for i in range(15):
        d=rng.choice([8,16,32]);m=rng.randint(2,10);h=rng.choice([.1,1.,10.]);n=rng.randint(8,12);extent=.5*h;span=rng.choice([math.pi,math.pi/2,1.1]);kind=rng.choice(['ramp','hann']);pad=rng.choice([2,4])
        if i%2:rowsin=analytic([[.1*h,-.15*h,.25*h,1.],[-.2*h,.1*h,.15*h,-.5]],d,m,h,span)
        else:rowsin=np.array([[rng.uniform(-1,1) for _ in range(d)]for _ in range(m)])
        a,b=ref_fbp(rowsin,h,n,extent,span,kind,pad)
        rows.append('|'.join(['b',str(d),str(m),repr(h),str(n),repr(extent),repr(span),kind,str(pad),csv(rowsin),csv(a),csv(b)]))
    return '\n'.join(rows)+'\n',direct_count
def symbolic():
    r,d,a,b,t=sp.symbols('r d a b t')
    assert sp.expand(4*(r-d)*(r+d)-4*(r*r-d*d))==0
    assert sp.expand((1-t)*a+t*b-(a+t*(b-a)))==0
def phantom():
    # Observed discretization, not universal or monotonic convergence.
    for d,m in [(32,32),(64,64),(128,128),(256,128)]:
        rows=analytic([[0,0,.4,1]],d,m,1.,math.pi);_,image=ref_fbp(rows,1.,48,.6,math.pi,'ramp',4)
        grid=(np.arange(48)-47/2)*1.2/48;xx,yy=np.meshgrid(grid,grid);rr=np.sqrt(xx*xx+yy*yy);mask=rr<.3;outside=rr>.5
        print(f'D={d} M={m}: interior mean={image[mask].mean():.8f}, outside RMSE={np.sqrt(np.mean(image[outside]**2)):.8f}')
if __name__=='__main__':
    symbolic();p=Path(__file__).resolve().parents[1]/'tests/fixtures/euclidean-fbp.tsv';data,direct=generate()
    if '--write' in sys.argv:p.write_text(data)
    else:assert p.read_text()==data
    print(f'{len(data.splitlines())} independent analytic/NumPy fixtures, {direct} high precision direct filters, two symbolic identities')
    if '--phantom' in sys.argv:phantom()
