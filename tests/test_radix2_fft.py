import unittest,math
from pathlib import Path
from python.radix2_fft import radix2_fft
from python.fourier import fourier_coefficients
def pairs(s):
    a=list(map(float,s.split(',')));return [a[i:i+2] for i in range(0,len(a),2)]
def error(a,b,scale):return max(abs(x-y)/scale for p,q in zip(a,b) for x,y in zip(p,q))
class Radix2FFTTests(unittest.TestCase):
    def test_fixtures(self):
        count=0
        for f in range(1,5):
            for line in Path(__file__).with_name('fixtures').joinpath(f'radix2-fft-{f}.txt').read_text().splitlines():
                d,a,b=line.split('|');inv=d=='1';x=pairs(a);expected=pairs(b);copy=[p[:] for p in x];scale=max(abs(z) for p in x for z in p)*(len(x) if inv else 1) or 1
                y=radix2_fft(x,inv);self.assertLess(error(y,expected,scale),2e-12);self.assertEqual(x,copy)
                if not inv:self.assertLess(error(y,[list(p[1:]) for p in fourier_coefficients([tuple(q) for q in x])],scale),2e-12)
                count+=1
        self.assertEqual(count,84)
    def test_guards(self):
        a=[[1,0],[0,1],[-1,0],[0,-1]];f=radix2_fft(a);self.assertEqual(f,[[0,0],[1,0],[0,0],[0,0]]);self.assertEqual(radix2_fft(f,True),a)
        t=math.ulp(0.0);self.assertEqual(radix2_fft([[t,0],[t,0]])[0][0],t)
        for a in [[],[[1,0],[2,0],[3,0]],[[float('nan'),0]],[[float('inf'),0]],[[1e101,0]],[[1]],[[True,0]],[[1,0],None],[[0,0]]*65537,[[10**1000,0]]]:
            with self.assertRaises(ValueError):radix2_fft(a)
        with self.assertRaises(ValueError):radix2_fft([[1,0]],1)
        with self.assertRaises(ValueError):radix2_fft([[3e100,0]],True)
        self.assertEqual(radix2_fft([[2e100,0]],True),[[2e100,0]])
        for n in [1024,8192,65536]:
            a=[[math.sin(j*.317),math.cos(j*.193)] for j in range(n)]
            self.assertLess(error(radix2_fft(radix2_fft(a),True),a,1),2e-12)
