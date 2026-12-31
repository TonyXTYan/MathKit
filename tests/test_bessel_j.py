import unittest
from pathlib import Path
from python.bessel_j import bessel_series_coefficients as co,bessel_j_jet as jet,bessel_positive_zeros as roots
class TestBesselJ(unittest.TestCase):
    def test_fixtures(self):
        for k in range(1,6):
            for line in (Path(__file__).parent/f'special-functions/bessel-j-fixtures-{k}.txt').read_text().splitlines():
                f=line.split('|');n=int(f[1])
                if f[0]=='c':
                    a=co(n,12);self.assertEqual(a['leadingNumerator'],f[2]);self.assertEqual(a['leadingDenominator'],f[3]);self.assertEqual(a['coefficients'],[list(v) for v in zip(f[4].split(','),f[5].split(','))])
                elif f[0]=='j':
                    x=float(f[2]);r=jet(n,x)
                    for j,(k2,w) in enumerate(zip(('value','derivative','secondDerivative'),map(float,f[3].split(',')))):
                        v=r[k2];self.assertLessEqual(abs(v-w),2e-12*(abs(w) if 0<abs(x)<1e-3 and w!=0 else max(1,abs(w))))
                        self.assertGreaterEqual(r['absoluteRoundoffIndicators'][j],0)
                        if r['relativeResolved'][j] and w!=0:self.assertEqual(v>0,w>0)
                else:
                    r=roots(n,3);self.assertEqual(r['status'],'complete-scan')
                    for m,z,w in zip(r['modes'],map(float,f[2].split(',')),map(float,f[3].split(','))):
                        self.assertLessEqual(abs(m['root']-z),2e-12*max(1,abs(z)));self.assertAlmostEqual(m['radialNormAtRootEstimate'],w,places=12);self.assertTrue(m['certificateValid']);self.assertLess(m['scanBracket'][0],z);self.assertLess(z,m['scanBracket'][1]);self.assertLess(m['refinedValues'][0]*m['refinedValues'][1],0)
    def test_guards_and_ode(self):
        for n,x in [(17,2),(-17,2),(1.5,1),(0,40.00000000000001),(1,5e-324),(0,float('nan')),(0,True)]:
            with self.assertRaises(ValueError):jet(n,x)
        for k in [0,13,1.5]:
            with self.assertRaises(ValueError):co(2,k)
        for k in [0,4,1.5]:
            with self.assertRaises(ValueError):roots(2,k)
        for n in range(-15,16):
            for x in [.25,3,8,20,39]:
                a,p,q=jet(n,x),jet(n-1,x),jet(n+1,x)
                self.assertLessEqual(abs(p['value']-q['value']-2*a['derivative']),2e-12)
                self.assertLessEqual(abs(x*x*a['secondDerivative']+x*a['derivative']+(x*x-n*n)*a['value']),2e-10)
                self.assertTrue(all(v<0 for v in a['analyticTailLogBounds']))
