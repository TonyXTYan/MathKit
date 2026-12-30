import pathlib
import sys
import unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'python'))
from simplicial_homology import simplicial_homology as H,simplicial_circle_degree as D
def csv(v):return ','.join(map(str,v))
def group(v):return ';'.join(csv(a) for a in v) if v else '-'
def groups(v):return '/'.join(group(a) for a in v)
def matrix(v):return '~'.join(group(c) for c in v) if v else '-'
def rows(r):return [groups(r['simplices']),'/'.join(matrix(m) for m in r['boundaryMatrices']),csv(r['ranks']),csv(r['betti']),str(r['euler']),groups(r['cycleBasis']),groups(r['boundaryBasis']),groups(r['homologyRepresentatives'])]
def drows(r):return [csv(r['steps']),csv(r['edgeCoefficients']),str(r['degree']),str(r['collapsedEdges']),str(r['netSteps'])]
def ints(s):return list(map(int,s.split(',')))
class TopologyTests(unittest.TestCase):
    def test_fixtures(self):
        lines=(pathlib.Path(__file__).parent/'fixtures'/'simplicial-homology.txt').read_text().splitlines();self.assertEqual(len(lines),120)
        for line in lines:
            f=line.split('|')
            if f[0]=='H':self.assertEqual(rows(H([] if f[1]=='-' else [ints(v) for v in f[1].split(';')])),f[2:])
            else:self.assertEqual(drows(D(int(f[1]),ints(f[2]))),f[3:])
    def test_guards(self):
        for f in ([[1,1]],[[1,2,3,4]],[[]],[[True]],[[float('nan')]],[[32]],[[1.5]],[[10**100]],[[0]]*33):
            with self.assertRaises(ValueError):H(f)
        for p in ([0,1],[0,2,0],[0,0.5,0],[True,True],[0,4,0],[0]*258):
            with self.assertRaises(ValueError):D(4,p)
        for n in (2,33,True,3.5):
            with self.assertRaises(ValueError):D(n,[0,0])
        self.assertEqual(H([])['betti'],[0,0,0]);self.assertEqual(H([[0,1],[1,2],[2,0]])['betti'],[1,1,0]);self.assertEqual(H([[0,1,2]])['betti'],[1,0,0])
        self.assertEqual(D(3,[0,1,2,0])['degree'],1);self.assertEqual(D(3,[0,2,1,0])['degree'],-1);self.assertEqual(D(3,[0,0])['collapsedEdges'],1)
