"""Independent high-precision direct DFT and actual NumPy FFT parity."""
from pathlib import Path
import sys,random,math
import mpmath as mp
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from python.radix2_fft import radix2_fft
from python.fourier import fourier_coefficients
def high_reference(a,inverse):
    n=len(a)
    with mp.workdps(100):
        z=[mp.mpc(x,y) for x,y in a];sign=1 if inverse else -1
        out=[]
        for k in range(n):
            val=mp.fsum(z[j]*mp.exp(sign*2j*mp.pi*k*j/n) for j in range(n))
            if not inverse:val/=n
            out.append([float(val.real),float(val.imag)])
        return out
def error(a,b,scale):return max((abs(x-y)/scale for p,q in zip(a,b) for x,y in zip(p,q)),default=0.0)
def csv(a):return ','.join(format(x,'.17g') for row in a for x in row)
def check():
    rng=random.Random(136);lines=[];worst=0;numworst=0;directworst=0;cases=[]
    for n in [1,2,4,8,16,32,64]:
        patterns=[[[1.,0.] if j==min(1,n-1) else [0.,0.] for j in range(n)],[[1.,-.5] for _ in range(n)],[ [(-1.)**j,.25*(-1.)**j] for j in range(n)]]
        for scale in [1.,1e-100,1e99]:patterns.append([[rng.uniform(-.5,.5)*scale,rng.uniform(-.5,.5)*scale] for _ in range(n)])
        for a in patterns:
            for inv in [False,True]:cases.append((a,inv))
    for a,inv in cases:
        expected=high_reference(a,inv);n=len(a);scale=max(abs(x) for p in a for x in p)*(n if inv else 1) or 1
        actual=radix2_fft(a,inv);worst=max(worst,error(actual,expected,scale))
        z=np.array([complex(*p) for p in a]);npv=np.fft.ifft(z)*n if inv else np.fft.fft(z)/n
        numworst=max(numworst,error(actual,[[v.real,v.imag] for v in npv],scale))
        if not inv:directworst=max(directworst,error(actual,[[p[1],p[2]] for p in fourier_coefficients([tuple(p) for p in a])],scale))
        assert error(actual,expected,scale)<2e-12
        lines.append('|'.join([str(int(inv)),csv(a),csv(expected)]))
    large_worst=0;roundtrip_worst=0
    for n in [1024,8192,65536]:
        a=[[rng.uniform(-.5,.5),rng.uniform(-.5,.5)] for _ in range(n)];z=np.array([complex(*p) for p in a]);f=radix2_fft(a);ref=np.fft.fft(z)/n;e=error(f,[[v.real,v.imag] for v in ref],1);large_worst=max(large_worst,e)
        rt=radix2_fft(f,True);e2=error(rt,a,1);roundtrip_worst=max(roundtrip_worst,e2);assert e<2e-12 and e2<2e-12
    print('high precision cases',len(cases),'max scaled error',worst,'NumPy small',numworst,'main DFT small',directworst,'NumPy large',large_worst,'large roundtrip',roundtrip_worst)
    return '\n'.join(lines)+'\n'
def write_chunks(data):
    chunk='';index=1
    for line in data.splitlines(keepends=True):
        if chunk and len(chunk)+len(line)>30000:
            Path(f'tests/fixtures/radix2-fft-{index}.txt').write_text(chunk);index+=1;chunk=''
        chunk+=line
    if chunk:Path(f'tests/fixtures/radix2-fft-{index}.txt').write_text(chunk)
if __name__=='__main__':write_chunks(check())
