import unittest,math
from pathlib import Path
from python import mcmc as P
ROWS=[l.split("\t") for p in sorted(Path(__file__).parent.glob("mcmc-fixtures-*.tsv")) for l in p.read_text().splitlines() if not l.startswith("#")]
def ns(s):return [] if s=="-" else [None if x=="null" else float(x) for x in s.split(",")]
def ints(s):return [] if s=="-" else list(map(int,s.split(",")))
def mat(s):return [ns(r) for r in s.split(";")]
def imat(s):return [ints(r) for r in s.split(";")]
def classvec(c):return [int(c["irreducible"]),-1 if c["period"] is None else c["period"],-1 if c["aperiodic"] is None else int(c["aperiodic"])]
class McmcTests(unittest.TestCase):
    def near(self,x,y,rel=False):
        if y is None:self.assertIsNone(x)
        else:self.assertIsNotNone(x);self.assertLessEqual(abs(x-y),2e-11*(max(1e-300,abs(y)) if rel else max(1,abs(y))),(x,y))
    def cmp(self,a,b,rel=False):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.near(x,y,rel)
    def matrix(self,a,b):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.cmp(x,y)
    def grid(self,a,b,near):
        self.assertEqual(len(a),len(b))
        for r,s in zip(a,b):
            self.assertEqual(len(r),len(s))
            for x,y in zip(r,s):
                if x!=y:self.assertTrue(near>0 and abs(x-y)<=1,(x,y))
    def cls(self,a,b,sensitive):
        if classvec(a)!=b:self.assertGreater(sensitive,0)
    def test_fixtures(self):
        for t,*a in ROWS:
            if t=="M":
                r=P.mh_kernel(ns(a[0]),mat(a[1]));self.cmp(r["target"],ns(a[2]));self.matrix(r["proposal"],mat(a[3]));self.matrix(r["kernel"],mat(a[4]));self.matrix(r["acceptance"],mat(a[5]));self.grid(r["proposalGridCounts"],imat(a[6]),r["nearProposalGridBoundaries"]);self.grid(r["acceptGridCounts"],imat(a[7]),r["nearAcceptanceGridBoundaries"]);self.matrix(r["gridKernel"],mat(a[8]));self.cls(r["idealClass"],ints(a[9]),r["nearBalancePairs"]);self.cls(r["gridClass"],ints(a[10]),r["nearProposalGridBoundaries"]+r["nearAcceptanceGridBoundaries"])
            elif t=="H":
                r=P.mh_sample(ns(a[0]),mat(a[1]),*map(int,a[2:5]));self.assertEqual(r["states"],ints(a[5]));self.assertEqual(r["proposals"],ints(a[6]));self.assertEqual(r["accepted"],ints(a[7]));self.assertEqual([r[k] for k in ("acceptCount","moveCount","seed")],list(map(int,a[8:])))
            elif t=="G":
                r=P.gibbs_kernel(mat(a[0]));self.cmp(r["target"],ns(a[1]));self.matrix(r["kernel"],mat(a[2]));self.matrix(r["gridKernel"],mat(a[3]));self.cls(r["idealClass"],ints(a[4]),0);self.cls(r["gridClass"],ints(a[5]),r["nearConditionalGridBoundaries"])
                for k,s in [("conditionalYGridCounts",a[6]),("conditionalXGridCounts",a[7])]:
                    for x,y in zip(r[k],s.split(";")):
                        if y=="-":self.assertIsNone(x)
                        else:self.grid([x],[ints(y)],r["nearConditionalGridBoundaries"])
            elif t=="T":
                r=P.gibbs_sample(mat(a[0]),*map(int,a[1:4]));self.assertEqual(r["states"],ints(a[4]));self.assertEqual(r["updates"],ints(a[5]));self.assertEqual(r["moveCount"],int(a[6]));self.assertEqual(r["seed"],int(a[7]))
            elif t=="R":
                r=P.rejection_reference(ns(a[0]),ns(a[1]));self.cmp(r["target"],ns(a[5]));self.cmp(r["proposal"],ns(a[6]));self.near(r["envelope"],float(a[7]),True);self.cmp(r["acceptance"],ns(a[8]));self.grid([r["proposalGridCounts"]],[ints(a[9])],r["nearProposalGridBoundaries"]);self.grid([r["acceptGridCounts"]],[ints(a[10])],r["nearAcceptanceGridBoundaries"]);self.near(r["gridAcceptance"],float(a[11]))
                s=P.rejection_samples(ns(a[0]),ns(a[1]),*map(int,a[2:5]));self.assertEqual(s["complete"],bool(int(a[12])));self.assertEqual(s["values"],ints(a[13]));self.assertEqual([s[k] for k in ("seed","attempts","acceptedBeforeExhaustion")],list(map(int,a[14:17])))
            elif t=="X":
                r=P.exact_kernel_certificate(ints(a[0]),imat(a[1]),int(a[2]));self.assertEqual([r[k] for k in ("detailedBalance","invariant","maxBalanceNumerator","maxInvarianceNumerator")],list(map(int,a[3:])))
            elif t=="A":self.assertEqual(P.exact_mh_acceptance(ints(a[0]),imat(a[1]),int(a[2]),int(a[3])),list(map(int,a[4:])))
            elif t=="D":
                r=P.mcmc_diagnostics(ns(a[0]),*map(int,a[1:4]));self.assertEqual(r["count"],int(a[4]));self.near(r["mean"],float(a[5]),True);self.near(r["variance"],float(a[6]),True);self.cmp(r["autocorrelation"],ns(a[7]));self.cmp([r["tau"],r["ess"]],ns(a[8]));self.assertEqual([r[k] for k in ("usedLags","windowExhausted","negativeCorrelation","constant")],list(map(int,a[9:])))
    def test_guards(self):
        rare=P.mh_kernel([1,2.**-399],[[0,1],[1,0]]);self.assertGreater(rare["kernel"][0][1],0);self.assertEqual(rare["gridKernel"][0][1],0);self.assertTrue(rare["idealClass"]["irreducible"]);self.assertFalse(rare["gridClass"]["irreducible"])
        hold=P.mh_kernel([1,math.nextafter(1.,2.)],[[0,1],[1,0]]);self.assertGreater(hold["kernel"][1][1],0);self.assertEqual(hold["gridKernel"][1][1],0);self.assertEqual(hold["idealClass"]["period"],1);self.assertEqual(hold["gridClass"]["period"],2);self.assertTrue(hold["lostHolds"]>0 and hold["nearBalancePairs"]>0 and hold["lostRejectionBins"]>0)
        zero=P.mh_kernel([1,0],[[0,1],[1,0]]);self.assertEqual(zero["kernel"],[[1,0],[0,1]]);self.assertEqual(zero["support"],[0])
        tie=P.mh_kernel([1,1],[[1,2**33-1],[1,1]]);self.assertEqual(tie["proposalGridCounts"][0][0],0);self.assertGreater(tie["nearProposalGridBoundaries"],0)
        w=[1,2,3];K=[[1,2,3],[3,1,2],[1,1,1]];r=P.mh_sample(w,K,0,42,30);p=P.mh_sample(w,K,0,42,10);q=P.mh_sample(w,K,p["states"][-1],p["seed"],20);self.assertEqual(p["states"]+q["states"][1:],r["states"]);self.assertEqual(p["proposals"]+q["proposals"],r["proposals"]);self.assertEqual(q["seed"],r["seed"])
        W=[[1,2],[3,4]];r=P.gibbs_sample(W,0,42,30);p=P.gibbs_sample(W,0,42,10);q=P.gibbs_sample(W,p["states"][-1],p["seed"],20);self.assertEqual(p["states"]+q["states"][1:],r["states"]);self.assertEqual(p["updates"]+q["updates"],r["updates"]);self.assertEqual(q["seed"],r["seed"])
        fail=P.rejection_samples([1,1],[1,1],42,4,2);self.assertEqual(fail,dict(complete=False,values=[],seed=42,attempts=2,acceptedBeforeExhaustion=2));self.assertEqual(P.rejection_samples([1,1],[1,1],42,4,2),fail)
        c=P.exact_kernel_certificate([1,1,1],[[0,4,0],[0,0,4],[4,0,0]],4);self.assertTrue(c["invariant"]);self.assertFalse(c["detailedBalance"])
        alt=P.mcmc_diagnostics([0,1,0,1,0,1],0,4);self.assertEqual(alt["ess"],6);self.assertTrue(alt["negativeCorrelation"]);self.assertFalse(alt["windowExhausted"]);self.assertIsNone(P.mcmc_diagnostics([.1,.1,.1],0,2)["ess"])
        for f,args in [(P.mh_kernel,([1,2.**-401],[[1,1],[1,1]])),(P.mh_kernel,([1,1],[[1,0],[0,0]])),(P.mh_sample,([1,0],[[0,1],[1,0]],1,0,1)),(P.mh_sample,([1],[[1]],0,42,8193)),(P.gibbs_kernel,([[1,2],[1]],)),(P.gibbs_sample,([[1,0],[0,1]],1,42,1)),(P.rejection_reference,([1,1],[1,0])),(P.rejection_samples,([1],[1],42,1,-1)),(P.mcmc_diagnostics,([1,2],0,2)),(P.mcmc_diagnostics,([1,2],0,0,2)),(P.exact_kernel_certificate,([1,1],[[2,3],[2,2]],4)),(P.exact_mh_acceptance,([0,1],[[1,1],[1,1]],0,1))]:
            with self.assertRaises(ValueError):f(*args)
