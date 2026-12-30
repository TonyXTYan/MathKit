import unittest,math,pathlib
from python.random_matrices import real_eigen2,symmetric_eigen,spectral_projector,symmetric_resolvent
def arr(s):return list(map(float,s.split(','))) if s else []
def mat(v,n):return [v[i*n:(i+1)*n] for i in range(n)]
def flat(a):return [v for r in a for v in r]
class SpectralDepth(unittest.TestCase):
    def close(self,a,b,s,tol=5e-12):
        self.assertEqual(len(a),len(b))
        for u,v in zip(a,b):self.assertLessEqual(abs(u-v),tol*s+5e-324)
    def test_fixtures(self):
        for f in pathlib.Path('tests/fixtures').glob('symmetric-spectral-depth-*.txt'):
            for l in f.read_text().splitlines():
                x=l.split('|')
                if x[0]=='E':
                    A=mat(arr(x[1]),2);g=real_eigen2(A);s=max(map(abs,flat(A))) or 1.
                    self.assertEqual(g['kind'],x[2])
                    if g['values'] is not None:self.close(flat(g['values']),arr(x[3]),s)
                    else:self.assertEqual(x[2],'unresolved')
                    continue
                n=int(x[1]);A=mat(arr(x[2]),n);s=max(map(abs,flat(A))) or 1.
                if x[0]=='S':
                    g=symmetric_eigen(A);self.close(g['values'],arr(x[3]),s);self.assertLess(math.hypot(*g['residualsScaled']),5e-13);self.assertLess(g['orthogonalityResidual'],5e-13)
                elif x[0]=='P':
                    g=spectral_projector(A,*arr(x[3]));self.assertEqual(g['rank'],int(x[4]));self.close(flat(g['projector']),arr(x[5]),1.)
                elif x[0]=='R':
                    g=symmetric_resolvent(A,float(x[3]));v=arr(x[4]);self.close(flat(g['matrix']),v,max(map(abs,v)) or 1.);self.assertLess(g['residual'],1e-10)
    def test_guards_and_cap(self):
        A=[[2 if i==j else 1 if i^1==j else 0 for j in range(32)] for i in range(32)]
        e=symmetric_eigen(A);self.close(e['values'],[1.]*16+[3.]*16,1.);self.assertEqual(spectral_projector(A,0,2)['rank'],16);self.assertLess(symmetric_resolvent(A,0)['residual'],1e-10)
        for a in [[],[[1,2]],[[True]],[[math.inf]],[[1e101]],[[1e-201]],[[1,0],[0,1e-101]],[[1,2],[3,1]],[[0]*33 for _ in range(33)]]:
            with self.assertRaises(ValueError):symmetric_eigen(a)
        for f,args in [(spectral_projector,([[1]],1,2)),(spectral_projector,([[1]],2,0)),(symmetric_resolvent,([[1]],1)),(symmetric_resolvent,([[1]],math.inf))]:
            with self.assertRaises(ValueError):f(*args)
        self.assertEqual(real_eigen2([[2**53,1],[0,2**53+1]])['kind'],'defective')
        a=5e99;d=-math.nextafter(a,0.);g=real_eigen2([[a,9e99],[-1e100,d]]);self.assertEqual(g['kind'],'complex');self.assertEqual(g['values'][0][0],a/2+d/2)
        self.assertEqual(real_eigen2([[1e100,1e100],[-1e100,-1e100]])['kind'],'unresolved')
        self.assertEqual(real_eigen2([[1e100,1e100],[1e100,1e100]])['kind'],'unresolved')
        A=[[1,2e-15],[2e-15,1+1e-13]];mid=(A[0][0]+A[1][1])/2
        with self.assertRaisesRegex(ValueError,'unresolved spectral subspace'):spectral_projector(A,.5,mid)
        cluster=spectral_projector([[1,2e-15,0],[2e-15,1+1e-13,0],[0,0,3]],.5,1.5)
        self.assertEqual(cluster['rank'],2);self.close(flat(cluster['projector']),[1,0,0,0,1,0,0,0,0],1.);self.assertLess(cluster['sensitivity'],1e-6)
        self.assertEqual(spectral_projector(A,.5,1.5)['projector'],[[1,0],[0,1]])
        self.assertEqual(spectral_projector(A,-1,0)['projector'],[[0,0],[0,0]])
