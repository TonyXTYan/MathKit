from pathlib import Path
from fractions import Fraction as F
from math import hypot
import sys,unittest
from python.lanczos_exponential import matrix_exp_taylor as exp,symmetric_lanczos as lanczos
def nums(s,fn=float):return list(map(fn,s.split(',')))
def mat(v,n):return [v[i*n:(i+1)*n] for i in range(n)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
class MatrixDepthTest(unittest.TestCase):
    def near(self,x,y,tol=1e-11):self.assertLessEqual(abs(x-y),tol*max(1,abs(x),abs(y)))
    def test_fixtures(self):
        for l in (Path(__file__).parent/'fixtures/lanczos-exponential.tsv').read_text().splitlines():
            v=l.split('|');n=int(v[1])
            if v[0]=='E':
                r=exp(mat(nums(v[5],int),n),int(v[2]),int(v[3]),int(v[4]))
                self.assertEqual(r['argumentNormInfinity'],v[6]);self.assertEqual(r['tailBound'],v[7]);self.assertEqual(','.join(x for row in r['matrix'] for x in row),v[8]);continue
            A=mat(nums(v[3]),n);g=lanczos(A,nums(v[4]),int(v[2]));e=nums(v[6]);m=g['basisDimension'];S=[[x/g['scale'] for x in r] for r in A]
            self.assertEqual(g['scale'],float(v[5]));self.assertLessEqual(m,int(v[2]));self.assertLess(g['basisOrthogonality'],1e-11);self.assertLess(g['ritzOrthogonality'],1e-11);self.assertLess(g['projectedAsymmetry'],1e-11)
            for j in range(m):
                q=[r[j] for r in g['ritzVectors']];theta=g['valuesScaled'][j]
                exact=[float(sum(F(x)*F(y) for x,y in zip(row,q))-F(theta)*F(q[i])) for i,row in enumerate(S)]
                res=hypot(*exact);self.assertLessEqual(abs(res-g['residualNormsScaled'][j]),3e-15*res)
                self.assertLessEqual(min(abs(theta-x) for x in e),g['spectralNeighborhoodScaled'][j]+1e-11)
                for i in range(m):
                    qi=[r[i] for r in g['basis']];qj=[r[j] for r in g['basis']];self.near(g['projected'][i][j],dot(qi,[dot(row,qj) for row in S]))
            if m==n:
                for x,y in zip(g['valuesScaled'],e):self.near(x,y)
    def test_guards(self):
        b=1+2*sys.float_info.epsilon;r=lanczos([[1,b],[b,b*b]],[b,-1],2)
        self.assertEqual(r['stopReason'],'near-breakdown');self.assertGreater(r['residualNormsScaled'][0],0);self.assertAlmostEqual(r['residualNormsScaled'][0]/2.693852775507012e-17,1,12)
        self.assertEqual(lanczos([[1,1e-100],[1e-100,1]],[1,0],2)['residualNormsScaled'][0],1e-100)
        with self.assertRaisesRegex(ValueError,'tiny Krylov product'):lanczos([[1,1e-100],[1e-100,1]],[1,1e-100],2)
        self.assertEqual(lanczos([[2,0],[0,3]],[1,0],2)['stopReason'],'computed-zero-residual')
        for args in [([[1]],1,1,3),([[1]],1,3,3),([[1]],0,2,13),([[True]],0,2,1)]:
            with self.assertRaises(ValueError):exp(*args)
        for args in [([[1,2],[3,1]],[1,0],2),([[1]],[0],1),([[1]],[1],2),([[1,0],[0,1e-101]],[1,0],2),([[1]],[True],1)]:
            with self.assertRaises(ValueError):lanczos(*args)
