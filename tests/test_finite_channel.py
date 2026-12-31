from pathlib import Path
import unittest
from python import finite_channel as P
ROWS=[l.split("\t") for f in sorted((Path(__file__).parent/"fixtures").glob("finite-channel-*.tsv")) for l in f.read_text().splitlines() if not l.startswith("#")]
def vec(s):return [None if x=="null" else float(x) for x in s.split(",")]
def ints(s):return list(map(int,s.split(",")))
def mat(s):return [ints(r) for r in s.split(";")]
class FiniteChannelTests(unittest.TestCase):
    def near(self,x,y):
        if y is None:self.assertIsNone(x)
        else:self.assertIsNotNone(x);self.assertLessEqual(abs(x-y),2e-11*max(1e-20,abs(y)),(x,y))
    def cmp(self,a,b):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.near(x,y)
    def test_fixtures(self):
        self.assertEqual(len(ROWS),460)
        for t,*a in ROWS:
            if t=="I":
                r=P.finite_channel_information(ints(a[0]),mat(a[1]));self.assertEqual(r["jointTicks"],mat(a[2]));self.assertEqual(r["outputTicks"],ints(a[3]));self.assertEqual(r["jointTotal"],int(a[4]));self.cmp([r[k] for k in ("inputEntropy","outputEntropy","conditionalEntropy","mutualInformation")],vec(a[5]));self.cmp(r["rowDivergences"],vec(a[6]));self.near(r["upperBound"],vec(a[7])[0]);self.assertEqual(r["lowerBound"],r["mutualInformation"])
            elif t=="C":
                W=mat(a[0]);N=int(a[1]);r=P.binary_channel_capacity_grid(W,N);lo,hi,C=vec(a[2]);self.cmp([r["lowerBound"],r["upperBound"]],[lo,hi]);self.assertTrue(r["lowerBound"]<=C+1e-14 and r["upperBound"]>=C-1e-14);self.assertEqual(r["examined"],N+1);self.assertEqual(sum(r["lowerPriorTicks"]),N);self.assertEqual(sum(r["upperPriorTicks"]),N);self.near(P.finite_channel_information(r["lowerPriorTicks"],W)["lowerBound"],r["lowerBound"]);self.near(P.finite_channel_information(r["upperPriorTicks"],W)["upperBound"],r["upperBound"]);self.assertEqual(r["dualGap"],r["upperBound"]-r["lowerBound"])
            elif t=="E":self.assertEqual(P.secded_encode(int(a[0])),int(a[1]))
            elif t=="D":
                r=P.secded_decode(int(a[0]));b=vec(a[1]);self.assertEqual(r["status"],["clean","correctedSingle","detectedDouble"][int(b[0])]);self.assertEqual([r[k] for k in ("syndrome","overallParity","corrected","correctedPosition","data")],b[1:])
            else:self.fail(t)
    def test_exhaustive_guards(self):
        count=0
        for d in range(16):
            w=P.secded_encode(d);self.assertEqual(P.secded_decode(w)["data"],d);count+=1
            for i in range(8):
                r=P.secded_decode(w^(1<<i));self.assertEqual([r["status"],r["corrected"],r["correctedPosition"],r["data"]],["correctedSingle",w,i+1,d]);count+=1
                for j in range(i+1,8):
                    r=P.secded_decode(w^(1<<i)^(1<<j));self.assertEqual([r["status"],r["corrected"],r["data"]],["detectedDouble",None,None]);count+=1
        self.assertEqual(count,592)
        r=P.finite_channel_information([1,0],[[1,0],[0,1]]);self.assertEqual(r["mutualInformation"],0);self.assertIsNone(r["upperBound"]);self.assertEqual(r["rowDivergences"],[0,None])
        self.assertGreater(P.finite_channel_information([999,1],[[500,500],[501,499]])["mutualInformation"],0);self.assertEqual(P.finite_channel_information([1,999],[[1,999],[1,999]])["mutualInformation"],0)
        self.assertNotEqual(P.secded_decode(P.secded_encode(0)^7)["data"],0)
        for f,a in [(P.finite_channel_information,([1],[[0]])),(P.finite_channel_information,([1,1],[[1,0],[1,1]])),(P.finite_channel_information,([1000,1],[[1],[1]])),(P.finite_channel_information,([1],[[1001]])),(P.finite_channel_information,([True],[[1]])),(P.binary_channel_capacity_grid,([[1]],100)),(P.binary_channel_capacity_grid,([[1],[1]],1)),(P.secded_encode,(16,)),(P.secded_decode,(256,)),(P.secded_decode,(1.2,))]:
            with self.assertRaises(ValueError):f(*a)
