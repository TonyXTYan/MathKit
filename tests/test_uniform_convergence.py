import unittest,math
from pathlib import Path
from python.uniform_convergence import *
def ints(s):return [] if s=='-' else list(map(int,s.split(':')))
class UniformTests(unittest.TestCase):
    def close(self,a,b):
        if b=='-':self.assertIsNone(a)
        else:
            b=float(b);self.assertTrue(a is not None and abs(a-b)<=3e-12*max(abs(b),1e-300),(a,b))
    def frac(self,a,b):self.assertEqual('-' if a is None else '/'.join(a),b)
    def test_refs(self):
        for line in (Path(__file__).parent/'fixtures/uniform-convergence.txt').read_text().splitlines():
            k,raw,out=line.split('|');a=raw.split(',');b=out.split(',')
            if k=='L':
                r=uniform_mean_law(*map(int,a))
                for key,v in zip(['cdfExact','survivalExact','pdfExact','varianceExact'],b):self.frac(r[key],v)
                self.close(r['normal']['cdf'],b[4]);self.close(r['normal']['survival'],b[5])
            elif k=='A':
                r=affine_uniform_law(*map(float,a))
                for key,v in zip(['pdf','cdf','survival','mean','variance','quantile'],b):self.close(r[key],v)
                for key,v in zip(['quantileInteriorResolved','cdfEndpointRounded','survivalEndpointRounded'],b[6:]):self.assertEqual(r[key],v=='1')
            elif k=='T':
                r=uniform_mean_tail(*map(int,a[:3]),a[3])
                for key,v in zip(['varianceExact','chebyshevExact','tailExact'],b):self.frac(r[key],v)
            elif k=='S':
                r=seeded_uniform_trace(*map(int,a));self.assertEqual(r['seed'],int(b[0]));self.assertEqual(r['numerators'],ints(b[1]));self.assertEqual(r['prefixNumerators'],ints(b[2]))
            elif k=='E':
                r=uniform_mean_experiment(*map(int,a[:5]),a[5]);self.assertEqual(r['seed'],int(b[0]));self.assertEqual(r['hits'],int(b[1]));self.assertEqual(r['draws'],int(b[2]));self.frac(r['idealCdfExact'],b[3]);self.assertEqual(r['meanNumerators'],ints(b[4]))
    def test_guards(self):
        all=seeded_uniform_trace(42,100);a=seeded_uniform_trace(42,37);b=seeded_uniform_trace(a['seed'],63);self.assertEqual(a['numerators']+b['numerators'],all['numerators']);self.assertEqual(b['seed'],all['seed'])
        e=uniform_mean_experiment(42,64,12,1,2,'copied');f=uniform_mean_experiment(42,1,12,1,2);self.assertEqual(e['meanNumerators'],[64*x for x in f['meanNumerators']]);self.assertEqual(e['seed'],f['seed']);self.assertEqual(e['idealVariance'],1/12);self.assertIsNone(e['normal'])
        self.assertFalse(affine_uniform_law(1,math.nextafter(1.,2.),1,.5)['quantileInteriorResolved'])
        for f,args in [(affine_uniform_law,(1,1,0,.5)),(affine_uniform_law,(0,1,0,1e-91)),(uniform_mean_law,(11,1,2)),(uniform_mean_tail,(3,0,1)),(seeded_uniform_trace,(-1,2)),(uniform_mean_experiment,(1,512,33,1,2))]:
            with self.assertRaises(ValueError):f(*args)
