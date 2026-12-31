import unittest,pathlib,math
from python.mps_mpo import mps_mpo_exact
def flat(x):return ",".join(flat(v) for v in x) if isinstance(x,(tuple,list)) else str(x)
def encode(c):return ";".join(flat(s) for s in c)
def read(s):
    c=[]
    for t in s.split(";"):
        l,r,*v=map(int,t.split(","));c.append([l,r,[v[i:i+2] for i in range(0,len(v),2)]])
    return c
def fields(z):
    return [flat(z['amplitudes']),flat(z['denseOperator']),encode(z['appliedSites']),flat(z['appliedAmplitudes']),str(z['normSquared']),flat(z['expectation']),"null" if z['normalizedExpectation'] is None else flat(z['normalizedExpectation']),str(int(z['hermitian'])),z['schmidtStatus'],"null" if z['schmidt'] is None else flat([z['schmidt'][k] for k in ('rank','normSquared','determinantNumerator')]),flat(list(z['complexProductCounts'].values()))]
class MpsMpoTest(unittest.TestCase):
    def test_fixtures(self):
        for n in range(2,5):
            for line in (pathlib.Path(__file__).parent/f'fixtures/mps-mpo-{n}.tsv').read_text().splitlines():
                m,o,*expected=line.split('\t');z=mps_mpo_exact(read(m),read(o));self.assertEqual(fields(z),expected);self.assertEqual(z['appliedAmplitudes'],z['denseApplied'])
                if z['schmidt']:
                    v=z['schmidt'];t=v['normSquared'];det=v['determinantNumerator'];self.assertAlmostEqual(v['probabilities'][1],det/(t*(t+math.sqrt(t*t-4*det))/2),places=14)
    def test_guards(self):
        x=[1,1,[[1,0],[0,0]]];i=[1,1,[[1,0],[0,0],[0,0],[1,0]]]
        for m in [[],[x],[x]*5,[[0,1,[]],x],[[1,2,[[1,0]]*4],x],[x,[1,2,[]]],[x,[1,1,[[3,0],[0,0]]]],[x,[1,1,[[False,0],[0,0]]]],[x,[1,1,[]]]]:
            with self.assertRaises(ValueError):mps_mpo_exact(m,[i,i])
        with self.assertRaises(ValueError):mps_mpo_exact([x,x],[i]*3)
