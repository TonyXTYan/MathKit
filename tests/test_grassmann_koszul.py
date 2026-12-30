import pathlib
import sys
import unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'python'))
from grassmann_koszul import grassmann_algebra as G,koszul_complex as K,koszul_chain_composition as M
def csv(a):return ','.join(map(str,a))
def mat(a):return ';'.join(csv(v) for v in a) if a else '-'
def grades(a):return '/'.join(csv(v) for v in a)
def cols(a):return '/'.join('~'.join(mat(c) for c in g) for g in a)
def opt(a):return 'null' if a is None else str(a)
def rg(r):return [csv(r[k]) for k in ('product','gradedSwapped','gradedCommutator','dLeft','dRight','dProduct','leibnizRhs','dSquaredLeft','dSquaredRight','berezin')]
def rk(r):return [grades(r['grades']),csv(r['dimensions']),cols(r['differential']),csv(r['ranks']),csv(r['betti']),str(int(r['exact'])),str(r['euler']),opt(r['pivot']),opt(r['homotopyScale']),'null' if r['homotopyNumerators'] is None else cols(r['homotopyNumerators'])]
def rm(r):return [mat(r[k]) for k in ('firstBladeMap','secondBladeMap','compositeGenerators','compositeBladeMap','sequentialBladeMap')]+[str(int(r['commuting']))]
def ints(s):return list(map(int,s.split(',')))
def pairs(s):return [ints(v) for v in s.split(';')]
class KoszulTests(unittest.TestCase):
    def test_fixtures(self):
        lines=(pathlib.Path(__file__).parent/'fixtures'/'grassmann-koszul.txt').read_text().splitlines();self.assertEqual(len(lines),120)
        for line in lines:
            f=line.split('|')
            if f[0]=='G':self.assertEqual(rg(G(ints(f[1]),ints(f[2]),ints(f[3]))),f[4:])
            elif f[0]=='K':self.assertEqual(rk(K(ints(f[1]))),f[2:])
            else:self.assertEqual(rm(M(ints(f[1]),ints(f[2]),ints(f[3]),pairs(f[4]),pairs(f[5]))),f[6:])
    def test_guards(self):
        for v in ([],[0]*5,[17],[True],[float('nan')],[1.5],[10**100]):
            with self.assertRaises(ValueError):K(v)
        with self.assertRaises(ValueError):G([1],[0],[0,0])
        with self.assertRaises(ValueError):G([1],[0,True],[0,0])
        with self.assertRaises(ValueError):G([1],[0,17],[0,0])
        with self.assertRaises(ValueError):M([1],[0],[0],[[0,1]],[[0,1]])
        with self.assertRaises(ValueError):M([0],[0],[0],[[1,1]],[[0,1]])
        with self.assertRaises(ValueError):M([0],[0],[0],[[0,5]],[[0,1]])
        with self.assertRaises(ValueError):M([0],[0],[0],[[0,True]],[[0,1]])
        self.assertEqual(G([1,2],[0,1,0,0],[0,1,0,0])['product'],[0,0,0,0])
        self.assertEqual(G([1,2],[0,1,0,0],[0,0,1,0])['product'],[0,0,0,1])
        self.assertEqual(K([0,0])['betti'],[1,2,1]);self.assertEqual(K([0,-2])['betti'],[0,0,0]);self.assertEqual(K([0,-2])['homotopyScale'],-2)
        self.assertEqual(M([0,0],[0,0],[0,0],[[0,1],[0,1]],[[0,1],[1,1]])['compositeBladeMap'][3],[0,0])
