import unittest
from pathlib import Path
from python.cp1_line_bundle import *
def ints(s):return list(map(int,s.split(',')))
LOCAL=('metric','connection','curvature','capFlux','complementFlux')
OV=('point','derivative','jacobianDet','metric','connection','pulledConnection','gaugeDifference','curvature')
class CP1LineBundleTests(unittest.TestCase):
    def test_fixtures(self):
        lines=Path(__file__).with_name('fixtures').joinpath('cp1-line-bundle.txt').read_text().splitlines();self.assertEqual(len(lines),248)
        for line in lines:
            typ,a,b,c,*rest=line.split('|')
            if typ=='C':
                r=cp1_chart_certificate(*ints(a));self.assertEqual([x for k in LOCAL for x in r[k]]+[r['chernNumber'],r['gaussianCurvature']],ints(b))
                if c=='-':self.assertIsNone(r['overlap'])
                else:self.assertEqual([x for k in OV for x in r['overlap'][k]],ints(c))
            elif typ=='W':
                r=cp1_clutching_certificate(*ints(a));self.assertEqual(r['phases'],ints(b));self.assertEqual(r['increments'],ints(c));self.assertEqual([r['denominator'],r['degree']],ints(rest[0]))
            else:self.fail(typ)
    def test_guards(self):
        for a in [(9,0,1,1),(0,-9,1,1),(0,0,0,1),(0,0,9,1),(0,0,1,5),(True,0,1,0),(0,0,.5,0),(0,0,1,float('nan'))]:
            with self.assertRaises(ValueError):cp1_chart_certificate(*a)
        for a in [(5,16,1),(1,2,1),(1,33,1),(1,16,0),(1,16,2),(2,4,1),(-2,4,-1),(4,7,1),(0,3,True),(0,3.5,1)]:
            with self.assertRaises(ValueError):cp1_clutching_certificate(*a)
        r=cp1_chart_certificate(0,0,1,-4);self.assertIsNone(r['overlap']);self.assertEqual(r['metric'],[1,1]);self.assertEqual(r['capFlux'],[0,1]);self.assertEqual(r['complementFlux'],[-4,1])
        for k in range(-4,5):
            a=cp1_chart_certificate(1,0,1,k);c=cp1_clutching_certificate(k,9,1);r=cp1_clutching_certificate(k,9,-1)
            self.assertEqual(a['chernNumber'],c['degree']);self.assertEqual(r['degree'],-c['degree']);self.assertTrue(all(x==k for x in c['increments']))
        p=cp1_chart_certificate(1,2,3,3);q=cp1_chart_certificate(2,4,6,3);self.assertEqual(p['metric'][0]*q['metric'][1],p['metric'][1]*q['metric'][0])
