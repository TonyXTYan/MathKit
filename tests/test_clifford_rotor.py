import unittest
from pathlib import Path
from python.sl2_clifford import clifford_rotor
def vec(s):return list(map(int,s.split(',')))
def flatten(x):
    if not isinstance(x,(list,tuple)):return [x]
    return [v for a in x for v in flatten(a)]
def enc(q):return '|'.join(','.join(map(str,flatten(q[k]))) for k in ('raw','denominator','matrixNumerator','actionNumerator','inverseRaw','inverseMatrixNumerator'))
class TestRotor(unittest.TestCase):
    def test_fixtures(self):
        rows=(Path(__file__).parent/'fixtures/clifford-rotor.tsv').read_text().splitlines();self.assertEqual(len(rows),120)
        for row in rows:
            a,v,b,e=row.split('\t');q=clifford_rotor(vec(a),vec(v),None if b=='-' else vec(b));c=q['composition'];self.assertEqual(enc(q['first'])+('|' + enc(c['after'])+'|'+enc(c['combined']) if c else ''),e)
            self.assertEqual(clifford_rotor([-x for x in vec(a)],vec(v))['first']['matrixNumerator'],q['first']['matrixNumerator'])
    def test_guards(self):
        for args in [([0]*4,[1,2,3]),([1,0,0,True],[1,2,3]),([1,0,0,17],[1,2,3]),([1,0,0,0],[1,2]),([1,0,0,0],[1,2,3],[0]*4)]:
            with self.assertRaises(ValueError):clifford_rotor(*args)
