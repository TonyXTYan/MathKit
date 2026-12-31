import unittest
from pathlib import Path
from python.analysis_certificates import *
def csv(xs):return ','.join(map(str,xs))
class AnalysisCertificateTests(unittest.TestCase):
    def test_oracle(self):
        for l in Path(__file__).with_name("analysis-certificates.tsv").read_text().splitlines():
            k,a,b,want=l.split('\t')
            v=list(map(int,a.split(',')))
            if k in ('reciprocal','half-geometric'):
                n=sequence_witness(k,*v);self.assertTrue(check_sequence_witness(k,*v,n))
                if n:self.assertFalse(check_sequence_witness(k,*v,n-1))
                got=str(n)
            elif k=='delta':
                d=quadratic_delta(*v);self.assertTrue(check_quadratic_delta(*v,*d));got=csv(d)
            elif k=='pointwise':
                lim,n=pointwise_power_witness(*v);self.assertTrue(check_pointwise_power_witness(*v,n));got=csv((lim,n))
            elif k=='nonuniform':
                a,b=nonuniform_power_witness(*v);got=csv(a+b)
            elif k=='inner':got=str(polynomial_inner_product_scaled(v,list(map(int,b.split(',')))))
            elif k=='projection':
                p=finite_legendre_projection(v,int(b))
                x,y,z=(p[i] for i in ('normSquaredScaled','projectionNormSquaredScaled','residualNormSquaredScaled'))
                self.assertEqual(x,y+z);self.assertGreaterEqual(y,0);self.assertGreaterEqual(z,0)
                self.assertTrue(all(t==0 for t in p['residualInnerProductsScaled']))
                got=';'.join(map(csv,[p['basisCoefficientsScaled'],p['projectedScaled'],p['residualScaled'],[x,y,z],p['residualInnerProductsScaled']]))
            else:self.fail('unknown fixture')
            self.assertEqual(got,want,l)
    def test_bounds(self):
        self.assertFalse(check_quadratic_delta(0,2,0,1,4,1,1))
        self.assertFalse(check_pointwise_power_witness(1,2,1,10,0))
        for f,args in [(sequence_witness,('x',1,1)),(sequence_witness,('reciprocal',True,1)),
                     (check_sequence_witness,('half-geometric',1,2,-1)),(quadratic_delta,(1001,0,0,1,2)),
                     (pointwise_power_witness,(2,1,1,1)),(nonuniform_power_witness,(0,)),
                     (finite_legendre_projection,([],1)),(finite_legendre_projection,([1.0],1)),(finite_legendre_projection,([1],6))]:
            with self.assertRaises(ValueError):f(*args)
