import unittest,pathlib
from python.number_theory_lattices import *
def arr(s):return list(map(int,s.split(',')))
def pairs(a):return [a[:2],a[2:]]
class NumberTheoryLatticeTests(unittest.TestCase):
    def test_fixtures(self):
        for line in pathlib.Path('tests/fixtures/number-theory-lattices.txt').read_text().splitlines():
            p=line.split('|')
            if p[0]=='cf':self.assertEqual(continued_fraction(int(p[1]),int(p[2])),[arr(r) for r in p[3].split(';')])
            else:self.assertEqual(reduce_lattice(arr(p[1]),arr(p[2])),dict(basis=pairs(arr(p[3])),transform=pairs(arr(p[4])),determinant=int(p[5]),reciprocalNumerators=pairs(arr(p[6])),reciprocalDenominator=int(p[7]),steps=int(p[8])))
    def test_guards(self):
        self.assertEqual(continued_fraction(-1,2),[[-1,-1,1,1,2],[2,-1,2,0,4]])
        for a in [(1,0),(1,-1),(1000001,1),(1.1,1),(True,1)]:
            with self.assertRaises(ValueError):continued_fraction(*a)
        for a in [([1,2],[2,4]),([10001,0],[0,1]),([1.5,0],[0,1]),([True,0],[0,1])]:
            with self.assertRaises(ValueError):reduce_lattice(*a)
        self.assertEqual(reduce_lattice([2,0],[1,2])['steps'],0)
