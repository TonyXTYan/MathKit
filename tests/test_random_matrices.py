import pathlib,unittest
from python.random_matrices import *
def arr(s):return list(map(float,s.split(',')))
class TestRandomMatrices(unittest.TestCase):
    def test_oracle(self):
        for f in pathlib.Path('tests/fixtures').glob('random-matrices-*.txt'):
            for line in f.read_text().splitlines():
                k,ns,ms,zs,es,vs,m1,m2,cs,b,a,sc=line.split('|')
                n,m,s=int(ns),int(ms),float(sc); c=n*(n+1)//2 if k=='goe' else n*n if k=='gue' else n*m
                z=ensemble_normals(k,n,m,123456789) if zs.startswith('seed:') else [0 if zs=='zero' else 1 if zs=='ones' else i%3-1 for i in range(c)] if zs in ('zero','ones','mod3') else arr(zs)
                g=ensemble_spectrum(k,n,m,z,arr(es))
                for x,y in zip(g['values'],arr(vs)): self.assertLessEqual(abs(x-y),2e-12*s+5e-324)
                self.assertLessEqual(abs(g['moment1']-float(m1)),2e-12*s+5e-324)
                self.assertLessEqual(abs(g['moment2']-float(m2)),2e-12*max(s*s,1e-300))
                self.assertEqual((g['counts'],g['below'],g['above']),(arr(cs),int(b),int(a)))
                self.assertTrue(all(x>=0 for x in g['spacings']))
    def test_bounds(self):
        self.assertEqual(spectral_histogram([-2,-1,0,1,2],[-1,0,1]),dict(counts=[1,2],below=1,above=1))
        with self.assertRaises(ValueError): spectral_histogram([2**53],[2**53,2**53+1])
        self.assertEqual(spectral_histogram([2**53+1],[2**53-1,2**53]),dict(counts=[1],below=0,above=0))
        self.assertEqual(spectral_histogram([-2**53-1],[-2**53,-2**53+1]),dict(counts=[1],below=0,above=0))
        self.assertEqual(ensemble_normals('gue',3,3,42),ensemble_normals('gue',3,3,42))
        for args in [('goe',1,2,[0]),('goe',17,17,[]),('gue',2,2,[0,0,0]),('goe',1,1,[1e-71]),('goe',1,1,[True]),('goe',1,1,[float('inf')]),('goe',True,1,[0])]:
            with self.assertRaises(ValueError): ensemble_matrix(*args)
        for edges in [[0,0],[0,float('nan')],[1,0]]:
            with self.assertRaises(ValueError): spectral_histogram([],edges)
        with self.assertRaises(ValueError): ensemble_normals('goe',1,1,-1)
        self.assertGreater(ensemble_spectrum('wishart',1,1,[1e-70],[-1,1])['moment2'],0)
