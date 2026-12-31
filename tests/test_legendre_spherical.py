import unittest,math
from pathlib import Path
from python.legendre_spherical import legendre_coefficients,legendre_jet,associated_legendre,spherical_harmonic,gauss_legendre
def nums(s):return list(map(float,s.split(',')))
class LegendreTests(unittest.TestCase):
    def close(self,a,b,t=2e-11):self.assertLessEqual(abs(a-b),t*max(1,abs(b)),(a,b))
    def rel(self,a,b,t=2e-11):
        if b==0:self.close(a,b,2e-13)
        else:self.assertLessEqual(abs(a-b),max(2*math.ulp(0.),t*abs(b)),(a,b))
    def vec(self,a,b):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.close(x,y)
    def test_reference(self):
        for k in range(1,5):
            for line in (Path(__file__).parent/f'special-functions/legendre-spherical-fixtures-{k}.txt').read_text().splitlines():
                f=line.split('|');l=int(f[1])
                if f[0]=='c':self.assertEqual(legendre_coefficients(l),dict(numerators=f[2].split(','),denominator=f[3]))
                elif f[0]=='j':
                    r=legendre_jet(l,float(f[2]));self.vec([r['value'],r['derivative'],r['secondDerivative']],nums(f[3]))
                elif f[0]=='a':
                    r=associated_legendre(l,int(f[2]),float(f[3]));a=nums(f[4]);self.rel(r['value'],a[0]);self.rel(r['polarDerivative'],a[1])
                elif f[0]=='s':
                    r=spherical_harmonic(l,int(f[2]),float(f[3]),float(f[4]))
                    for key,i in [('value',5),('thetaDerivative',6),('phiDerivative',7)]:self.vec(r[key],nums(f[i]))
                    self.rel(r['amplitude'],float(f[8]));self.rel(r['normalization'],float(f[9]))
                    if f[10]=='null':self.assertIsNone(r['absSquared'])
                    else:self.rel(r['absSquared'],float(f[10]),4e-11)
                    if f[11]=='null':self.assertIsNone(r['logAbsSquared'])
                    else:self.close(r['logAbsSquared'],float(f[11]),1e-11)
                else:
                    r=gauss_legendre(l);self.vec(r['nodes'],nums(f[2]));self.vec(r['weights'],nums(f[3]));self.assertTrue(r['certificateValid']);self.assertEqual(r['theoreticalDegree'],2*l-1)
    def test_orthogonality(self):
        r=gauss_legendre(16);nw=list(zip(r['nodes'],r['weights']))
        for l in range(16):
            for k in range(16):self.close(sum(w*legendre_jet(l,x)['value']*legendre_jet(k,x)['value'] for x,w in nw),2/(2*l+1) if l==k else 0,2e-13)
            for m in range(-l,l+1):self.close(2*math.pi*sum(w*spherical_harmonic(l,m,math.acos(x),0)['absSquared'] for x,w in nw),1,2e-13)
    def test_guards(self):
        for l in [-1,17,1.5,True,float('inf')]:
            with self.assertRaises(ValueError):legendre_jet(l,0)
        for x in [-1.0000000000000002,1.0000000000000002,float('nan'),True]:
            with self.assertRaises(ValueError):legendre_jet(2,x)
        with self.assertRaises(ValueError):spherical_harmonic(2,1,2**-61,0)
        with self.assertRaises(ValueError):gauss_legendre(0)
        r=spherical_harmonic(16,16,2**-59,0);self.assertNotEqual(r['amplitude'],0);self.assertIsNone(r['absSquared']);self.assertTrue(math.isfinite(r['logAbsSquared']))
