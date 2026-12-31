import unittest,math
from pathlib import Path
from python.elementary_calculus import *
class ElementaryTests(unittest.TestCase):
    def close(self,a,b,t=2e-12):
        if b is None:self.assertIsNone(a)
        else:self.assertTrue(a is not None and abs(a-b)<=t*max(1e-300,abs(b)),(a,b))
    def test_refs(self):
        for line in (Path(__file__).parent/'fixtures/elementary-calculus.txt').read_text().splitlines():
            k,raw,out=line.split('|');a=raw.split(',');b=[None if x=='-' else float(x) for x in out.split(',')]
            if k=='I':
                r=elementary_integral(a[0],float(a[1]),float(a[2]));self.close(r['value'],b[0])
            elif k=='V':
                l,a0,a1,b0,b1=map(float,a);r=affine_washer_volume(l,[a0,a1],[b0,b1]);self.close(r['quadraticMean'],b[0]);self.close(r['volume'],b[1])
            elif k=='P':
                r=power_improper_integral(*map(float,a))
                for key,v in zip(['partial','total','tail'],b):self.close(r[key],v)
            elif k=='T':
                r=elementary_taylor(a[0],float(a[1]),int(a[2]));self.assertLessEqual(abs(r['value']-b[0]),r['roundoffIndicator']+2e-14*abs(b[0]));self.close(r['logRemainderBound'],b[1]);self.close(r['reference'],b[2])
            elif k=='H':
                r=alternating_harmonic(int(a[0]))
                for key,v in zip(['partial','limit','remainderBound','remainderSign'],b):self.close(r[key],v)
            elif k=='F':
                r=flat_taylor_counterexample(float(a[0]));self.close(r['value'],b[0]);self.close(r['logValue'],b[1]);self.assertEqual(r['positive'],bool(b[2]))
            elif k=='G':
                r=geometric_series(float(a[0]),int(a[1]))
                for key,v in zip(['partial','total','tail','logAbsTail'],b):self.close(r[key],v)
    def test_guards(self):
        for f in ('sin','cos'):self.assertFalse(elementary_integral(f,-32.053442346937864,-13.20388642539883)['relativeResolved'])
        self.close(elementary_integral('cos',-32.053442346937864,-13.20388642539883)['value'],2.206626163859953e-13)
        self.assertFalse(elementary_taylor('sin',math.pi,23)['relativeResolved']);self.assertTrue(elementary_taylor('sin',math.pi,13)['relativeResolved'])
        for f,a in [(elementary_integral,('bad',0,1)),(elementary_integral,('cos',0,5e-324)),(affine_washer_volume,(1,[1,0],[0,1])),(power_improper_integral,(17,1)),(elementary_taylor,('sin',1,65)),(alternating_harmonic,(0,)),(geometric_series,(2.1,1)),(flat_taylor_counterexample,(1e-141,))]:
            with self.assertRaises(ValueError):f(*a)
