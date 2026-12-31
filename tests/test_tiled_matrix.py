import pathlib,unittest
from python.tiled_matrix import *
def vec(s):return list(map(float,s.split(',')))
class TiledMatrixTests(unittest.TestCase):
 def test_fixture(self):
    for file in sorted(pathlib.Path(__file__).parent.glob('fixtures-tiled-matrix-*.txt')):
      for row in file.read_text().splitlines():
       f=row.split('|');key,a,b,c=f[:4]
       if key=='M':
        m,k,n,t=map(int,a.split(','));A,B=vec(b),vec(c);r=tiled_matmul(A,B,m,k,n,t);want=vec(f[4])
        self.assertEqual(r['products'],m*k*n)
        for u,v in zip(r['values'],want):self.assertLessEqual(abs(u-v),2e-13*max(1e-300,abs(v)))
        for tile in [1,3,7,32,64]:
         q=tiled_matmul(A,B,m,k,n,tile);self.assertEqual(q['values'],r['values']);self.assertEqual(q['recovered'],r['recovered'])
       elif key=='R':
        r=deterministic_reduction(vec(a));lo,tree,acc=vec(b);self.assertEqual(r['sequential'],lo);self.assertEqual(r['tree'],tree);self.assertLessEqual(abs(r['accurate']-acc),2e-13*max(1e-300,abs(acc)));self.assertEqual(r['treeAdds'],int(c))
       else:
        r=deterministic_scan(vec(a));self.assertEqual(r['tree'],vec(b))
        for u,v in zip(r['accurate'],vec(c)):self.assertLessEqual(abs(u-v),2e-13*max(1e-300,abs(v)))
        self.assertEqual(r['treeAdds'],int(f[4]))
 def test_adverse(self):
    r=tiled_matmul([2.**450,1,-2.**450],[2.**450,1,2.**450],1,3,1);self.assertEqual(r['values'],[1]);self.assertEqual(r['recovered'],1)
    x=[1e100,1,-1e100,1];r=deterministic_reduction(x);s=deterministic_scan(x);self.assertEqual(r['tree'],0);self.assertEqual(s['tree'][-1],1);self.assertEqual(r['accurate'],2);self.assertEqual(s['accurate'][-1],2)
    self.assertEqual(tiled_matmul([2.**-450],[2.**-450],1,1,1)['values'],[2.**-900])
    for f in (lambda:tiled_matmul([1],[1],0,1,1),lambda:tiled_matmul([1],[1],1,1,1,65),lambda:tiled_matmul([1],[1],1,2,1),lambda:tiled_matmul([float('nan')],[1],1,1,1),lambda:tiled_matmul([2.**-451],[1],1,1,1),lambda:tiled_matmul([2.**451],[1],1,1,1),lambda:tiled_matmul([True],[1],1,1,1),lambda:deterministic_scan([]),lambda:deterministic_reduction([float('inf')])):
      with self.assertRaises(ValueError):f()
