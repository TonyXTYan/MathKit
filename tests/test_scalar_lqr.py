import pathlib,unittest
from python.scalar_lqr import scalar_lqr_exact
def enc(v):return ",".join("/".join(map(str,x)) if isinstance(x,list) else str(x)+"/1" for x in v) if isinstance(v,list) else str(v)+"/1"
def fields(z):return [enc(z['horizon']),enc(sum(z['H'],[])),enc(z['g'])]+[enc(z[k]) for k in ('P','D','K','optimalControls','optimalStates','candidateStates','lambda','gradient')]+['/'.join(map(str,z[k])) for k in ('optimalCost','candidateCost','gap')]+[enc(z['bellman']),'/'.join(map(str,z['quadraticGap']))]
class ScalarLqrTest(unittest.TestCase):
    def test_fixtures(self):
        for line in (pathlib.Path(__file__).parent/'fixtures/scalar-lqr.tsv').read_text().splitlines():
            a,u,*expected=line.split('\t');self.assertEqual(fields(scalar_lqr_exact(*map(int,a.split(',')),list(map(int,u.split(','))))),expected)
    def test_guards(self):
        for a in [(3,1,1,1,1,0,[0]),(1,1,-1,1,1,0,[0]),(1,1,1,0,1,0,[0]),(1,1,1,1,0,0,[0]),(1,1,1,1,1,9,[0]),(1,1,1,1,1,0,[]),(1,1,1,1,1,0,[False]),(1,1,1,1,1,0,[9]),(-2,2,4,4,1,-8,[8]*4)]:
            with self.assertRaises(ValueError):scalar_lqr_exact(*a)
