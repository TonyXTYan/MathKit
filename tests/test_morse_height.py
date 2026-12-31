from pathlib import Path
import unittest
from python.morse_height import sphere_height as sphere, torus_height as torus
class MorseTest(unittest.TestCase):
    def near(self,x,s):
        y=float(s);self.assertTrue(x==0 if y==0 else abs(x-y)<=5e-12*abs(y),(x,y))
    def test_fixtures(self):
        for row in (Path(__file__).parent/'fixtures/morse-height.tsv').read_text().splitlines():
            lhs,rhs=row.split('\t');s,*v=lhs.split(',');R,r,*a=map(int,v);q=sphere(a) if s=='sphere' else torus(R,r,a)
            kind,total,diff,levels,pts=rhs.split('|')
            self.assertEqual(q['kind'],kind);self.assertEqual(q['morse'],kind=='isolated');self.assertEqual(q['indexSignSum'],None if total=='-' else int(total))
            self.assertEqual(q.get('saddleSquaredDifference','-'),diff);self.assertEqual(q['levels'],[] if levels=='-' else [x.split(',') for x in levels.split(';')])
            if kind=='isolated':
                p=pts.split(';');self.assertEqual(len(q['criticalPoints']),len(p))
                for x,o in zip(p,q['criticalPoints']):
                    id,idx,degree,su,sv,*nums=x.split(',');self.assertEqual(o['id'],id);self.assertEqual(o['index'],int(idx));self.assertEqual(o['localDegree'],int(degree));self.assertEqual(o['hessianSigns'],[int(su),int(sv)])
                    for y,z in zip(o['position']+[o['height']]+o['hessianDiagonal'],nums):self.near(y,z)
            elif kind=='criticalCircles':
                for x,o in zip(pts.split(';'),q['criticalCircles']):
                    id,z,R,h,k,j=x.split(',');self.assertEqual(o['id'],id);self.assertEqual(o['center'],[0,0,int(z)]);self.assertEqual(o['radius'],int(R));self.assertEqual(o['height'],int(h));self.assertEqual(o['transverseHessian'],int(k));self.assertEqual(o['transverseIndex'],int(j))
            else:self.assertFalse(q['criticalPoints'] or q['criticalCircles'])
    def test_guards(self):
        self.assertTrue(torus(5,3,[3,0,4])['morse'])
        for a in [None,[],[1,2,True],[1,2,10001],[1,2,0.5]]:
            with self.assertRaises(ValueError):sphere(a)
        for R,r in [(1,1),(2,0),(3,3),(10001,1)]:
            with self.assertRaises(ValueError):torus(R,r,[1,2,3])
