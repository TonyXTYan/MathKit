import unittest
from pathlib import Path
from python.gaussian_wick import *
def ints(s):return [] if s=='-' else list(map(int,s.split(',')))
def rows(s,n):
    a=ints(s);return [a[i:i+n] for i in range(0,len(a),n)]
class GaussianWickTests(unittest.TestCase):
    def test_fixtures(self):
        lines=Path(__file__).with_name('fixtures').joinpath('gaussian-wick.txt').read_text().splitlines();self.assertEqual(len(lines),195)
        for line in lines:
            typ,p,a,b,*rest=line.split('|')
            if typ=='W':
                r=formal_wick_certificate(rows(a,int(p)),ints(b));self.assertEqual([r['momentNumerator'],r['pairingCount']],ints(rest[0]));self.assertEqual(r['branches'],rows(rest[1],5))
            elif typ=='G':
                q=ints(a);r=gaussian_chain_certificate(int(p),q,ints(b));self.assertEqual(r['continuants'],ints(rest[0]));self.assertEqual(r['precision'],rows(rest[1],len(q)));self.assertEqual(r['inverseNumerators'],rows(rest[2],len(q)));self.assertEqual([r['determinant'],r['twiceAction'],*r['normalizationSquared'],r['momentNumerator'],r['pairingCount'],r['momentDenominator']],ints(rest[3]));self.assertEqual(r['branches'],rows(rest[4],5))
            else:self.fail(typ)
    def test_guards(self):
        for c,l in [([],[]),([[1,0]],[]),([[1,2],[1,1]],[]),([[9]],[0]),([[True]],[]),([[1]],[1]),([[1]],[0.5]),([[1]],[0]*11),([[1]],[float('nan')])]:
            with self.assertRaises(ValueError):formal_wick_certificate(c,l)
        for a in [(-1,[1],[]),(5,[1],[]),(0,[],[]),(0,[0]*9,[]),(0,[9],[]),(0,[True],[]),(0,[1],[1]),(0,[1],[0]*5),(0,[1],[False]),(0,[float('nan')],[])]:
            with self.assertRaises(ValueError):gaussian_chain_certificate(*a)
        r=formal_wick_certificate([[-8]],[0]*10);self.assertEqual((r['pairingCount'],r['momentNumerator']),(945,-945*8**5))
        self.assertEqual(formal_wick_certificate([[1]],[]),dict(momentNumerator=1,pairingCount=1,branches=[]))
        self.assertEqual(formal_wick_certificate([[1]],[0])['pairingCount'],0)
        g=gaussian_chain_certificate(0,[1],[0,0]);self.assertEqual((g['twiceAction'],g['momentNumerator'],g['momentDenominator']),(2,1,2))
