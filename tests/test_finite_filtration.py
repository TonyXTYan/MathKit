import unittest
from pathlib import Path
from python.finite_filtration import *
def seq(s):return [int(x) for x in s.split(",")]
def mat(s):return [seq(x) for x in s.split(";")]
def pairs(v):return [v[i:i+2] for i in range(0,len(v),2)]
def fixture(n):return Path("tests/fixtures/"+n).read_text().splitlines()
class FiniteFiltrationTests(unittest.TestCase):
    def test_process(self):
        lines=fixture("finite-filtration.tsv");self.assertEqual(len(lines),70)
        for line in lines:
            w,p,x,t,f,m,y,e=line.split("\t");W=seq(w);P=mat(p);X=mat(x);T=seq(t);F=list(map(bool,seq(f)));M=[] if m=="-" else list(map(pairs,mat(m)));Y=mat(y);E=pairs(seq(e))
            self.assertEqual(finite_filtration_certificate(W,P,X,T),dict(refining=F[0],adapted=F[1],martingale=F[2],stoppingTime=F[3],nextMeans=M,stopped=Y,stoppedAdapted=F[4],stoppedMartingale=F[5],initialExpectation=E[0],terminalExpectation=E[1],stoppedExpectation=E[2]))
            if len(P)>1:self.assertEqual(finite_conditional_mean_exact(W,X[1],P[0]),M[0])
    def test_distributions(self):
        lines=fixture("standard-distributions.tsv");self.assertEqual(len(lines),136)
        for line in lines:
            k,a,b,*y=line.split("\t");a=float(a);want=[None if x=="-" else float(x) for x in y]
            got=[exponential_quantile_reference(a,float(b))] if k=="Q" else list((exponential_distribution_reference(a,float(b)) if k=="E" else geometric_distribution_reference(a,int(b))).values())
            for i,(v,w) in enumerate(zip(got,want)):
                if w is None:self.assertIsNone(v)
                else:self.assertLessEqual(abs(v-w),max(1e-13 if k!="Q" and i in (3,4) else 5e-324,abs(w)*5e-12))
    def test_guards(self):
        w=[1,1];p=[[0,0],[0,1]];x=[[0,0],[-1,1]]
        self.assertEqual(finite_conditional_mean_exact([1,2],[1,0],[0,0]),[[1,3],[1,3]])
        c=finite_filtration_certificate(w,p,x,[1,1]);self.assertTrue(c["martingale"] and c["stoppingTime"] and c["stoppedMartingale"]);self.assertEqual(c["stoppedExpectation"],[0,1])
        self.assertFalse(finite_filtration_certificate(w,p,x,[0,1])["stoppingTime"])
        for W in [[],[0,1],[-1,1],[1,True],[1,1.2],[1,10**6+1],[1]*129]:self.assertRaises(ValueError,finite_filtration_certificate,W,p,x,[1,1])
        for P in [[],[[0,0],[0,2]],[[0,0],[0,True]],[[0,0]]*33]:self.assertRaises(ValueError,finite_filtration_certificate,w,P,x,[1,1])
        for X in [[[0,0],[0,1.2]],[[0,0],[0,10**6+1]],[[0,0],[1]],[[0,0],[0,True]]]:self.assertRaises(ValueError,finite_filtration_certificate,w,p,X,[1,1])
        for t in [[0,2],[1,-1],[False,1],[0,.5]]:self.assertRaises(ValueError,finite_filtration_certificate,w,p,x,t)
        for r in [0,-1,1e-110,1e101,float("inf"),float("nan"),True,10**1000]:self.assertRaises(ValueError,exponential_distribution_reference,r,0)
        for v in [1e-110,1e101,float("inf"),True]:self.assertRaises(ValueError,exponential_distribution_reference,1,v)
        for u in [-1,1,1.1,1e-110,True]:self.assertRaises(ValueError,exponential_quantile_reference,1,u)
        for a in [0,1.1,1e-110,True]:self.assertRaises(ValueError,geometric_distribution_reference,a,0)
        for k in [-1,10**6+1,.5,True]:self.assertRaises(ValueError,geometric_distribution_reference,.5,k)
        self.assertEqual(exponential_distribution_reference(1e100,8e-98)["survival"],0)
        self.assertGreater(exponential_distribution_reference(1e100,8e-98)["pdf"],0)
        self.assertGreater(geometric_distribution_reference(1e-100,0)["cdf"],0)
