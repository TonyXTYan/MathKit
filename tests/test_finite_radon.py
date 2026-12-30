import pathlib,unittest
from python.finite_radon import *
def arr(s):return list(map(int,s.split(',')))
def rows(a,n):return [a[i:i+n] for i in range(0,len(a),n)]
class FiniteRadonTests(unittest.TestCase):
    def test_fixtures(self):
        cases=0
        for f in pathlib.Path('tests/fixtures').glob('finite-radon-*.txt'):
            for line in f.read_text().splitlines():
                cases+=1;q=line.split('|');p=int(q[1])
                if q[0]=='fa':
                    d=arr(q[2]);self.assertEqual(radon_forward(p,arr(q[3]),d),rows(arr(q[5]),p));self.assertEqual(radon_adjoint(p,rows(arr(q[4]),p),d),arr(q[6]))
                elif q[0]=='slice':self.assertEqual(radon_slice(p,arr(q[2]),int(q[3]),int(q[4])),dict(frequency=arr(q[5]),projectionBuckets=arr(q[6]),imageBuckets=arr(q[6])))
                elif q[0]=='rec':self.assertEqual(radon_reconstruct(p,rows(arr(q[3]),p),int(q[2])),dict(numerators=arr(q[4]),denominator=int(q[5]),backprojection=arr(q[6]),normalResidual=arr(q[7])))
                else:
                    g=radon_disk(p,int(q[2]),int(q[3]));self.assertEqual(g['chordSquared'],arr(q[4]));self.assertLessEqual(abs(g['chord']-float(q[5])),2e-14*max(float(q[5]),1e-300))
        self.assertEqual(cases,156)
    def test_guards(self):
        for x in [(4,[0],[0]),(2,[0,0,0,0],[0,0]),(2,[0,0,0,0],[]),(2,[0,0,0,0],[3]),(2,[0,0,0,10001],[0]),(2,[0,0,0,True],[0]),(2.,[0,0,0,0],[0])]:
            with self.assertRaises(ValueError):radon_forward(*x)
        with self.assertRaises(ValueError):radon_adjoint(2,[[0,1000001]],[0])
        with self.assertRaises(ValueError):radon_reconstruct(2,[[0,0]],0)
        with self.assertRaises(ValueError):radon_slice(2,[0,0,0,0],0,2)
        with self.assertRaises(ValueError):radon_disk(0,0,1)
        self.assertEqual(radon_disk(9,-9,1),dict(chordSquared=[0,1],chord=0))
        for p in (2,3,5,7):
            x=[1]+[0]*(p*p-1);y=[0,1]+[0]*(p*p-2)
            self.assertEqual(radon_forward(p,x,[0]),radon_forward(p,y,[0]))
            g=radon_reconstruct(p,[[1]+[-1]*(p-1) for _ in range(p+1)])
            self.assertEqual(g['numerators'][0]*p,(2*p-1)*g['denominator'])
