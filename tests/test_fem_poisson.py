import unittest
from pathlib import Path
from python.fem_poisson import poisson_fem_1d
def flatten(a):
    t=a["trial"]
    groups=[a["elementStiffness"],[v for r in a["elementLoads"] for v in r],a["stiffnessDiagonal"],a["stiffnessOffDiagonal"],a["loads"],a["values"],a["slopes"],a["weakResidual"],[a["energy"]],[t["energy"]],[t["gap"]],[t["variationEnergy"]],t["weakResidual"]]
    return [','.join(r) for r in groups]
def nums(s):return list(map(int,s.split(',')))
class TestFem(unittest.TestCase):
    def test_exact(self):
        for line in (Path(__file__).parent/'fixtures/fem-poisson.tsv').read_text().splitlines():
            k,m,f,l,r,t,*expected=line.split('|')
            self.assertEqual(flatten(poisson_fem_1d(nums(m),nums(f),int(l),int(r),k,nums(t))),expected)
    def test_invalid_and_optional(self):
        self.assertEqual(poisson_fem_1d([0,2],[1,0,0],0,0,"flux")["values"],["0","2"])
        self.assertIsNone(poisson_fem_1d([0,1],[0,0,0],0,1)["trial"])
        for args in [([0,0],[0,0,0],0,0),([1,0],[0,0,0],0,0),([0,9],[0,0,0],0,0),([0,1],[9,0,0],0,0),([0,1],[0,0,0],True,0),([0,1],[0,0,0],0,17),([0,1],[0,0,0],0,0,"foo"),([0,1],[0,0,0],0,1,"dirichlet",[0,0])]:
            with self.assertRaises(ValueError):poisson_fem_1d(*args)
