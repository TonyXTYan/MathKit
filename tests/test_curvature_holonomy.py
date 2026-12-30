import pathlib
import sys
import unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'python'))
from curvature_holonomy import warped_metric as M,warped_parallel_transport as P,gauge_holonomy as G
def canon(v):return 'null' if v is None else str(int(v)) if type(v) is bool else str(v)
def rows(r):return [','.join(canon(x) for x in (v if isinstance(v,list) else [v])) for v in r.values()]
def ints(s):return list(map(int,s.split(',')))
def points(s):
    a=ints(s);return [a[i:i+2] for i in range(0,len(a),2)]
class CurvatureHolonomyTests(unittest.TestCase):
    def test_fixtures(self):
        lines=(pathlib.Path(__file__).parent/'fixtures'/'curvature-holonomy.txt').read_text().splitlines();self.assertEqual(len(lines),150)
        for line in lines:
            f=line.split('|');a=ints(f[1])
            if f[0]=='M':r=M(a,int(f[2]),int(f[3]));n=4
            elif f[0]=='P':r=P(a,points(f[2]),int(f[3]));n=4
            else:r=G(a,ints(f[2]),points(f[3]),int(f[4]));n=5
            self.assertEqual(rows(r),f[n:],line)
    def test_guards(self):
        for x in (float('nan'),float('inf'),True,1.5,17,-10**50):
            with self.assertRaises(ValueError):M([1,0,0],x,1)
        for s in (0,17,True,1.5):
            with self.assertRaises(ValueError):M([1,0,0],0,s)
        with self.assertRaises(ValueError):M([0,1,0],0,1)
        with self.assertRaises(ValueError):P([0,0,1],[[-1,0],[1,0]],1)
        with self.assertRaises(ValueError):P([-1,0,1],[[-2,0],[2,0]],1)
        with self.assertRaises(ValueError):P([1,0,0],[[0,0]],1)
        with self.assertRaises(ValueError):P([1,0,0],[[0,0]]*34,1)
        with self.assertRaises(ValueError):G([0]*6,[0]*6,[[0,0],[17,0]],1)
        path=[[0,0],[1,0],[1,1],[0,1],[0,0]]
        self.assertEqual(P([1,0,1],path,1)['angle'],'-2')
        self.assertEqual(P([1,0,1],path[::-1],1)['angle'],'2')
        self.assertIsNone(P([1,0,1],path[:-1],1)['curvatureFlux'])
        self.assertEqual(G([0,0,0,0,1,0],[1,2,3,4,5,6],path,1)['gaugedPhase'],'1')
