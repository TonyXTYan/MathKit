import unittest,math
from pathlib import Path
from python.bessel_y import bessel_y_jet as jet,bessel_y_coefficients as co
from python.bessel_j import bessel_j_jet
class TestBesselY(unittest.TestCase):
    def test_fixtures(self):
        files=list((Path(__file__).parent/'special-functions').glob('bessel-y-fixtures-*.txt'));self.assertGreaterEqual(len(files),3)
        for file in files:
            for line in file.read_text().splitlines():
                f=line.split('|');n=int(f[1])
                if f[0]=='c':
                    r=co(n,12);self.assertEqual(r['orderSign'],int(f[2]))
                    a=[] if f[3]=='-' else [[v.split(':')[0],v.split(':')[1]] for v in f[3].split(',')]
                    self.assertEqual(r['singular'],[dict(power=int(p),ratio=q.split('/')) for p,q in a]);self.assertEqual(r['harmonicWeights'],[v.split('/') for v in f[4].split(',')])
                else:
                    r=jet(n,float(f[2]));z=[r[k] for k in ('value','derivative','secondDerivative')]
                    for i,(v,w) in enumerate(zip(z,map(float,f[3].split(',')))):
                        self.assertLessEqual(abs(v-w),3e-12*max(1,abs(w)));self.assertLessEqual(abs(v-w),r['absoluteRoundoffIndicators'][i]+1e-300)
                        if r['relativeResolved'][i] and w!=0:self.assertEqual(v>0,w>0);self.assertIsNotNone(r['relativeIndicators'][i])
                        else:self.assertIsNone(r['relativeIndicators'][i])
                    for v,w in zip([r[k] for k in ('jValue','jDerivative','jSecondDerivative')],map(float,f[4].split(','))):self.assertLessEqual(abs(v-w),3e-12*max(1,abs(w)))
                    self.assertLess(abs(r['wronskianResidual']),4e-12);self.assertLess(abs(r['normalizedOdeResidual']),4e-12)
    def test_guards_reuse(self):
        for n,x in [(17,2),(-17,2),(1.5,1),(0,math.nextafter(8,math.inf)),(1,0),(1,-1),(1,5e-324),(0,float('nan')),(0,True),(0,math.nextafter(2**-30,0))]:
            with self.assertRaises(ValueError):jet(n,x)
        for q in [0,13,1.5]:
            with self.assertRaises(ValueError):co(2,q)
        for n in range(17):
            for x in [2**-30,.25,3,6,8]:
                a,b,p=jet(n,x),jet(-n,x),bessel_j_jet(n,x)
                for v,w in zip(('jValue','jDerivative','jSecondDerivative'),('value','derivative','secondDerivative')):self.assertEqual(a[v],p[w])
                for v in ('value','derivative','secondDerivative'):self.assertEqual(b[v],(-1)**n*a[v])
                self.assertEqual(a['singularTerms'],n);self.assertEqual(a['regularTerms'],97)
        r=jet(0,.8935769662791675);self.assertFalse(r['relativeResolved'][0]);self.assertIsNone(r['relativeIndicators'][0])
