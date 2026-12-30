import unittest
from pathlib import Path
from python.bayes_feature_gp import *
def seq(s):return [int(x) for x in s.split(",")]
def mat(s):return [seq(x) for x in s.split(";")]
def flat(x):return "-" if x is None else ",".join(map(flat,x)) if isinstance(x,list) else str(x)
def fixture(n):return Path("tests/fixtures/"+n).read_text().splitlines()
class BayesTests(unittest.TestCase):
    def same(self,g,w):self.assertEqual(list(map(flat,g.values())),w)
    def test_bayes(self):
        A=fixture("finite-bayes.tsv");B=fixture("beta-binomial.tsv");self.assertEqual(len(A),66);self.assertEqual(len(B),72)
        for l in A:
            p,q,*w=l.split("\t");self.same(finite_bayes_exact(seq(p),seq(q)),w)
        for l in B:
            p,*w=l.split("\t");self.same(beta_binomial_exact(*seq(p)),w)
    def test_gp(self):
        S=fixture("spd-conditioning.tsv");G=fixture("feature-gp.tsv");self.assertEqual(len(S),59);self.assertEqual(len(G),60)
        for l in S:
            a,b,*w=l.split("\t");self.same(exact_spd_conditioning_solve(mat(a),seq(b)),w)
        for l in G:
            x,u,y,n,*w=l.split("\t");self.same(exact_feature_gaussian(mat(x),mat(u),seq(y),int(n)),w)
    def test_guards(self):
        self.assertEqual(finite_bayes_exact([1,0],[0,10000]),dict(evidence=[0,1],prior=[[1,1],[0,1]],posterior=None))
        self.assertEqual(beta_binomial_exact(1,1,1,1,2),dict(posterior=[2,1],countEvidence=[1,2],mean=[2,3],variance=[1,18],predictive=[[1,6],[1,3],[1,2]]))
        g=exact_feature_gaussian([[1]],[[1],[0],[-1]],[2],1);self.assertEqual(g["posteriorMean"],[[1,1],[0,1],[-1,1]]);self.assertEqual(g["posteriorCovariance"],[[[1,2],[0,1],[-1,2]],[[0,1],[0,1],[0,1]],[[-1,2],[0,1],[1,2]]])
        for p,l in [([],[]),([0],[1]),([1],[1,2]),([1],[10001]),([True],[1]),([1],[False]),([1.5],[1]),([1]*129,[1]*129)]:self.assertRaises(ValueError,finite_bayes_exact,p,l)
        for a in [(0,1,1,1,1),(1,17,1,1,1),(1,1,17,1,1),(1,1,1,2,1),(1,1,1,1,17),(True,1,1,1,1)]:self.assertRaises(ValueError,beta_binomial_exact,*a)
        for H in [[],[[0]],[[1,1],[1,1]],[[1,2],[2,1]],[[1,2],[3,1]],[[4097]],[[True]],[[1,2],[3]]]:self.assertRaises(ValueError,exact_spd_conditioning_solve,H,[1]*len(H))
        large=[[4001,7,11,13,17,19],[7,4013,23,29,31,37],[11,23,4021,41,43,47],[13,29,41,4027,53,59],[17,31,43,53,4049,61],[19,37,47,59,61,4051]]
        self.assertRaisesRegex(ValueError,"reduced rational",exact_spd_conditioning_solve,large,[1]*6)
        for a in [([],[[1]],[1],1),([[1]],[[]],[1],1),([[1]],[[1]],[1],0),([[1]],[[1]],[1],65),([[9]],[[1]],[1],1),([[1]],[[True]],[1],1),([[1]],[[1]],[65],1),([[1]],[[1]],[],1),([[1,2,3,4,5]],[[1]],[1],1)]:self.assertRaises(ValueError,exact_feature_gaussian,*a)
