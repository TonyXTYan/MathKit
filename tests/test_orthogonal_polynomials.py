import pathlib, unittest, math
from python.orthogonal_polynomials import orthogonal_coefficients, orthogonal_jet, orthogonal_norm_squared, orthogonal_mode
class OrthogonalTests(unittest.TestCase):
    def test_reference(self):
        for row in (pathlib.Path(__file__).parent/'special-functions/orthogonal-fixtures.tsv').read_text().splitlines():
            f,n,x,c,*rest=row.split('\t'); n=int(n);x=float(x)
            v,d,d2,t0,t1,t2,norm,mode,mt=map(float,rest)
            self.assertEqual(orthogonal_coefficients(f,n),list(map(int,c.split(','))))
            for actual,expected,tol in zip(orthogonal_jet(f,n,x),[v,d,d2],[t0,t1,t2]):
                self.assertAlmostEqual(actual,expected,delta=tol)
            self.assertAlmostEqual(orthogonal_norm_squared(f,n),norm,delta=2e-15*norm)
            self.assertAlmostEqual(orthogonal_mode(f,n,x),mode,delta=mt)
    def test_domains(self):
        for f in ('hermite','laguerre'):
            for n in (-1,13,1.5,math.nan,True,'1'):
                self.assertRaises(ValueError,orthogonal_jet,f,n,1)
            for x in (math.inf,math.nan,True,'1',33,-9):
                self.assertRaises(ValueError,orthogonal_jet,f,2,x)
        self.assertRaises(ValueError,orthogonal_jet,'laguerre',2,-math.ulp(0.0))
        self.assertRaises(ValueError,orthogonal_coefficients,'unknown',2)
