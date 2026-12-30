import unittest
from pathlib import Path
from python.perturbation_asymptotics import *
def ints(s):return list(map(int,s.split(',')))
AKEYS=('coefficientDenominator','denominator','sum','next','lower','upper','residualNumerator','residualDenominator','positiveLevelLower','positiveLevelUpper')
LKEYS=('denominator','sum','next','lower','upper','nextRatioNumerator','nextRatioDenominator')
class PerturbationAsymptoticsTests(unittest.TestCase):
    def test_fixtures(self):
        lines=Path(__file__).with_name('fixtures').joinpath('perturbation-asymptotics.txt').read_text().splitlines();self.assertEqual(len(lines),230)
        for line in lines:
            typ,args,*v=line.split('|')
            if typ=='A':
                r=avoided_crossing_certificate(*ints(args));self.assertEqual(r['coefficients'],ints(v[0]));self.assertEqual(r['terms'],ints(v[1]));self.assertEqual([r[k] for k in AKEYS],ints(v[2]))
            elif typ=='L':
                r=laplace_endpoint_certificate(*ints(args));self.assertEqual([z for row in r['rows'] for z in row],ints(v[0]));self.assertEqual([r[k] for k in LKEYS],ints(v[1]))
            else:self.fail(typ)
    def test_guards(self):
        for v in [(0,0,0),(-1,0,0),(17,0,0),(1,-1,0),(1,9,0),(1,0,5),(1,0,-1),(True,0,0),(1,.5,0),(1,0,float('nan')),(float('inf'),0,0)]:
            with self.assertRaises(ValueError):avoided_crossing_certificate(*v)
        for v in [(0,0),(33,0),(1,-1),(1,9),(True,0),(1,.5),(float('nan'),1)]:
            with self.assertRaises(ValueError):laplace_endpoint_certificate(*v)
        for i in range(9):
            for n in range(4):
                a=avoided_crossing_certificate(1,i,n);b=avoided_crossing_certificate(1,i,n+1)
                self.assertEqual(b['sum'],a['sum']+a['next']);self.assertGreaterEqual(b['lower'],a['lower']);self.assertLessEqual(b['upper'],a['upper'])
        a=laplace_endpoint_certificate(1,8);self.assertEqual(a['next'],40320);self.assertGreater(a['upper']-a['lower'],1)
        self.assertEqual(avoided_crossing_certificate(16,0,4)['positiveLevelLower'],16*8388608)
