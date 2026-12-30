import pathlib
import sys
import unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'python'))
from sl2_clifford import sl2_representation as R,sl2_tensor_decomposition as T,clifford_product as C
def csv(a):return ','.join(map(str,a))
def mat(a):return ';'.join(csv(v) for v in a)
def towers(s):return '/'.join(f"{v['highestWeight']},{v['casimir']}:"+'~'.join(mat(t) for t in v['tower']) for v in s)
def rr(r):return [str(r['highestWeight']),str(r['dimension']),csv(r['weights']),csv(r['raising']),csv(r['lowering']),csv(r['metricDiagonal']),csv(r['commutatorDiagonal']),csv(r['casimirDiagonal'])]
def tr(r):return [str(r['dimension']),towers(r['summands'])]
def cr(r):
    p=r['pauliRepresentation'];return [csv(r[k]) for k in ('product','reverseA','reverseB','reverseProduct','normA','normB')]+['null' if p is None else '/'.join(mat(p[k]) for k in ('left','right','product','matrixProduct'))]
def ints(s):return list(map(int,s.split(',')))
class SpinTests(unittest.TestCase):
    def test_fixtures(self):
        lines=(pathlib.Path(__file__).parent/'fixtures'/'sl2-clifford.txt').read_text().splitlines();self.assertEqual(len(lines),122)
        for line in lines:
            f=line.split('|')
            if f[0]=='R':self.assertEqual(rr(R(int(f[1]))),f[2:])
            elif f[0]=='T':self.assertEqual(tr(T(int(f[1]),int(f[2]))),f[3:])
            else:self.assertEqual(cr(C(ints(f[1]),ints(f[2]),ints(f[3]))),f[4:])
    def test_guards(self):
        for m in (-1,13,True,float('nan'),1.5,10**100):
            with self.assertRaises(ValueError):R(m)
        for m in (-1,7,True,float('inf')):
            with self.assertRaises(ValueError):T(m,1)
        for s in ([],[0],[True],[2],[1]*5):
            with self.assertRaises(ValueError):C(s,[0,0],[0,0])
        with self.assertRaises(ValueError):C([1],[0,17],[0,0])
        with self.assertRaises(ValueError):C([1],[0,True],[0,0])
        with self.assertRaises(ValueError):C([1,1],[0,0],[0,0])
        self.assertEqual(R(1)['weights'],[1,-1])
        self.assertEqual([s['highestWeight'] for s in T(1,1)['summands']],[2,0])
        self.assertEqual(C([-1],[0,1],[0,1])['product'],[-1,0])
        self.assertEqual(C([1,1],[0,1,0,0],[0,0,1,0])['product'],[0,0,0,1])
        self.assertEqual(C([1,1],[0,0,1,0],[0,1,0,0])['product'],[0,0,0,-1])
