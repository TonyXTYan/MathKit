import unittest
from pathlib import Path
from python.su2_gauge_transport import su2_multiply,su2_inverse,su2_transport,su2_gauge_certificate,su2_cocycle
def ints(s):return list(map(int,s.split(',')))
def qs(s):return [] if s=='-' else list(map(ints,s.split(';')))
def edges(s):
    return [[int(a),int(b),ints(q)] for a,b,q in (row.split(':') for row in s.split(';'))]
class SU2Test(unittest.TestCase):
    def test_fixtures(self):
        for line in (Path(__file__).parent/'fixtures/su2-gauge-transport.tsv').read_text().splitlines():
            f=line.split('|')
            if f[0]=='m':self.assertEqual(su2_multiply(ints(f[1]),ints(f[2])),ints(f[3]),line)
            elif f[0]=='i':self.assertEqual(su2_inverse(ints(f[1])),ints(f[2]),line)
            elif f[0]=='c':
                v=su2_cocycle(ints(f[1]),ints(f[2]),ints(f[3]));self.assertEqual(v['composed'],ints(f[4]));self.assertEqual(v['consistent'],bool(int(f[5])))
            elif f[0]=='t':
                v=su2_transport(edges(f[1]),ints(f[2]));self.assertEqual(v['transport'],ints(f[3]));self.assertEqual(v['trace'],None if f[4]=='-' else ints(f[4]));self.assertEqual(v['factors'],qs(f[5]))
            else:
                v=su2_gauge_certificate(edges(f[1]),ints(f[2]),qs(f[3]))
                self.assertEqual(v['original']['transport'],ints(f[4]));self.assertEqual(v['transformed']['transport'],ints(f[5]));self.assertEqual(v['expected'],ints(f[5]));self.assertEqual(v['transformedEdges'],edges(f[6]));self.assertEqual(v['transformed']['trace'],None if f[7]=='-' else ints(f[7]));self.assertEqual(v['transformed']['factors'],qs(f[8]));self.assertTrue(v['covariance']);self.assertEqual(v['traceInvariant'],True if v['original']['closed'] else None)
    def test_guards(self):
        q=[3,4,0,0,5];p=[1,0,0,0,1]
        for _ in range(11):p=su2_multiply(q,p)
        self.assertEqual(p[4],5**11)
        with self.assertRaises(ValueError):su2_multiply(q,p)
        for b in [[True,0,0,0,1],[1,1,0,0,1],[1,0,0,0,-1],[1.,0,0,0,1]]:
            with self.assertRaises(ValueError):su2_inverse(b)
        id=[1,0,0,0,1]
        for e,pa in [([[0,0,id]],[0]),([[0,1,id],[1,0,id]],[0,1]),([],[0,1]),([],[0]*34)]:
            with self.assertRaises(ValueError):su2_transport(e,pa)
        self.assertEqual(su2_transport([], [15])['trace'],[2,1])
