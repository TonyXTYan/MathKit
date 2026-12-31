import unittest, math
from pathlib import Path
from python import continuous_probability as P
ROWS=[line.split('\t') for line in (Path(__file__).parent/'continuous-probability-fixtures.tsv').read_text().splitlines() if not line.startswith('#')]
class ContinuousTests(unittest.TestCase):
    def near(self,a,b):self.assertLessEqual(abs(a-b),max(5e-323,1e-11*abs(b)),(a,b))
    def absnear(self,a,b):self.assertLessEqual(abs(a-b),2e-13,(a,b))
    def test_fixtures(self):
        for t,*a in ROWS:
            if t in ('N','P'):
                r=P.normal_law(float(a[0])) if t=='N' else P.poisson_law(float(a[0]),int(a[1]));k=1 if t=='N' else 2
                for key,v in zip(('pdf' if t=='N' else 'pmf','cdf','survival'),a[k:]):self.near(r[key],float(v))
            elif t=='Q':self.near(P.normal_quantile(float(a[0])),float(a[1]));self.near(P.normal_quantile(float(a[0]),True),-float(a[1]))
            elif t=='K':self.assertEqual(P.poisson_quantile(float(a[0]),float(a[1])),int(a[2]))
            elif t=='U':self.assertEqual(P.open_uniform(int(a[0])),dict(value=float(a[1]),seed=int(a[2])))
            elif t=='S':
                kind,seed,n,l,vals,end=a;seed,n,l=int(seed),int(n),float(l);r=P.continuous_samples(kind,seed,n,l);self.assertEqual(r['seed'],int(end))
                for x,y in zip(r['values'],map(float,vals.split(','))):self.absnear(x,y)
                u=P.continuous_samples(kind,seed,3,l);v=P.continuous_samples(kind,u['seed'],n-3,l);self.assertEqual(u['values']+v['values'],r['values']);self.assertEqual(v['seed'],r['seed'])
            elif t=='C':
                r=P.mean_coverage(int(a[0]),int(a[1]),int(a[2]),float(a[3]));self.assertEqual(r['seed'],int(a[4]));self.assertEqual(r['hits'],int(a[5]))
                for k,v in zip(('coverage','mc_se','bias','rmse','standard_error','critical','half_width'),a[6:13]):self.absnear(r[k],float(v))
                for x,y in zip(r['estimates'],map(float,a[13].split(','))):self.absnear(x,y)
    def test_boundary(self):
        p=math.exp(-.5)
        for q in [p,math.nextafter(p,0),math.nextafter(p,1)]:
            with self.assertRaisesRegex(ValueError,'unresolved'):P.poisson_quantile(.5,q)
        self.assertEqual(P.poisson_quantile(.5,p-1e-10),0);self.assertEqual(P.poisson_quantile(.5,p+1e-10),1)
        for u in [0,1,float('nan'),float('inf'),1e-301,True]:
            with self.assertRaises(ValueError):P.normal_quantile(u)
            with self.assertRaises(ValueError):P.poisson_quantile(1,u)
        for l in [-1,.124,65,float('nan')]:
            with self.assertRaises(ValueError):P.poisson_law(l,0)
        for f,args in [(P.normal_law,(39,)),(P.poisson_law,(1,257)),(P.open_uniform,(-1,)),(P.continuous_samples,('normal',0,0,False)),(P.mean_coverage,(0,256,4096))]:
            with self.assertRaises(ValueError):f(*args)
        self.assertEqual(P.continuous_samples('poisson',42,0,0),dict(values=[],seed=42))
        for s in [0,2**32-1]:
            prev=(s-1013904223)*pow(1664525,-1,2**32)%(2**32);u=P.open_uniform(prev);self.assertEqual(u['seed'],s);self.assertEqual(u['value'],(s+.5)/2**32)
