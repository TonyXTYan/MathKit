import unittest,math,pathlib
from python.svd import economy_svd,truncated_economy_svd,economy_pca
def arr(s):return list(map(float,s.split(','))) if s else []
def mat(a,m,n):return [a[i*n:(i+1)*n] for i in range(m)]
def flat(a):return [v for r in a for v in r]
def scale(a):return max(map(abs,flat(a))) or 1.
class WideDepth(unittest.TestCase):
    def close(self,a,b,s,tol=5e-11):
        self.assertEqual(len(a),len(b))
        for v,w in zip(a,b):self.assertLessEqual(abs(v-w),tol*s+5e-324)
    def orth(self,Q,p):
        for i in range(p):
            for j in range(p):self.assertLess(abs(sum(r[i]*r[j] for r in Q)-float(i==j)),1e-10)
    def test_fixtures(self):
        for f in pathlib.Path('tests/fixtures').glob('wide-svd-pca-depth-*.txt'):
            for l in f.read_text().splitlines():
                x=l.split('|');m,n=int(x[1]),int(x[2]);A=mat(arr(x[3]),m,n);p=min(m,n);s=scale(A)
                if x[0]=='S':
                    rt,k=float(x[4]),int(x[5]);g=economy_svd(A,rt);t=truncated_economy_svd(A,k,rt)
                    self.assertEqual(len(g['left']),m);self.assertEqual(len(g['right']),n);self.assertTrue(all(len(r)==p for r in g['left']+g['right']));self.orth(g['left'],p);self.orth(g['right'],p)
                    self.close(g['singularValues'],arr(x[8]),s);self.assertEqual(g['rankAmbiguous'],bool(int(x[7])))
                    if not g['rankAmbiguous']:self.assertEqual(g['rank'],int(x[6]))
                    self.assertTrue(all(v==0 for v in g['effectiveSingularValues'][g['rank']:]))
                    self.assertEqual(t['componentsUsed'],min(k,g['rank']))
                    residual=math.hypot(*(v/s-t['matrix'][i][j]/s for i,r in enumerate(A) for j,v in enumerate(r)))
                    self.close([residual,t['residualNorm']/s],[float(x[9])]*2,1.);self.assertLess(t['energyDiscrepancy'],1e-10)
                else:
                    g=economy_pca(A,int(x[5]),bool(int(x[4])));std=arr(x[8]);variance=arr(x[10]);cov=arr(x[11]);S=float(x[13])
                    self.assertEqual(g['rank'],int(x[6]));self.close(g['mean'],arr(x[7]),s);self.close(g['standardDeviation'],std,max(map(abs,std)) or 1.)
                    self.assertEqual(g['constantColumns'],list(map(bool,arr(x[9]))));self.close(g['explainedVariance'],variance,max(map(abs,variance)) or 1.);self.close(flat(g['covariance']),cov,max(map(abs,cov)) or 1.)
                    self.assertEqual(len(g['components']),n);self.assertTrue(all(len(r)==p for r in g['components']));self.orth(g['components'],p);self.close([g['residualNorm']/S],[float(x[12])],1.);self.assertLess(g['energyDiscrepancy'],1e-10)
    def test_guards_and_cap(self):
        A=[[16-i if j==i or j==i+16 else 0 for j in range(128)]for i in range(16)]
        g=economy_svd(A);t=truncated_economy_svd(A,3);self.assertEqual(g['rank'],16);self.assertTrue(g['transposed']);self.orth(g['left'],16);self.orth(g['right'],16);self.close(g['singularValues'],[math.sqrt(2)*(16-i) for i in range(16)],32);self.assertLess(t['energyDiscrepancy'],1e-10)
        h=economy_svd(list(zip(*A)));self.assertFalse(h['transposed']);self.close(h['singularValues'],g['singularValues'],32)
        z=economy_svd([[0,0,0],[0,0,0]]);self.assertEqual(z['rank'],0);self.orth(z['left'],2);self.orth(z['right'],2)
        self.assertTrue(economy_svd([[1,0,0],[0,1e-12,0]])['rankAmbiguous'])
        x=economy_pca([[1,2,8,0],[2,6,8,1],[3,10,8,2]],1,True);self.assertEqual(x['constantColumns'],[False,False,True,False]);self.close([r[i] for i,r in enumerate(x['covariance'])],[1,1,0,1],1);self.close(x['standardDeviation'],[1,4,0,1],4)
        y=economy_pca([[1e-160,2e-160,4e-160],[2e-160,3e-160,4e-160],[3e-160,4e-160,4e-160]],1,True);self.close([r[i] for i,r in enumerate(y['covariance'])],[1,1,0],1)
        for a in [[],[[1],[1,2]],[[math.inf]],[[True]],[[1e101]],[[1e-201]],[[1,1e-101]],[[0]*17 for _ in range(17)],[[0]*129]]:
            with self.assertRaises(ValueError):economy_svd(a)
        for f,args in [(economy_svd,([[1]],1e-13)),(truncated_economy_svd,([[1,2]],2)),(economy_pca,([[1,2]],0)),(economy_pca,([[1],[2]],1,1)),(economy_pca,([[1e-160],[2e-160]],1,False))]:
            with self.assertRaises(ValueError):f(*args)
        repeated=[[2,0,0],[0,2,0]]
        self.assertTrue(economy_svd(repeated)['basisAmbiguous']);self.assertTrue(truncated_economy_svd(repeated,1)['selectionAmbiguous'])
        image=[[1+i*j+i*i*(j%7) for j in range(64)] for i in range(16)]
        low=truncated_economy_svd(image,1);full=truncated_economy_svd(image,3)
        self.assertEqual(full['rank'],3);self.assertLess(full['relativeResidual'],1e-10);self.assertGreater(low['relativeResidual'],full['relativeResidual']+1e-4)
