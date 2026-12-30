import unittest
from pathlib import Path
from python.stochastic_reference import *
def seq(s):return [int(x) for x in s.split(",")]
def fl(s):return [float(x) for x in s.split(",")]
def fixture(n):return Path("tests/fixtures/"+n).read_text().splitlines()
class StochasticTests(unittest.TestCase):
    def close(self,a,b):
        if b is None:self.assertIsNone(a)
        else:self.assertLessEqual(abs(a-b),max(5e-324,abs(b)*5e-12))
    def trace(self,g,p,v):
        self.assertEqual(g["path"],p);self.assertEqual([g[k] for k in ("quadraticVariation","leftIntegral","rightIntegral","twiceMidpointIntegral")],v)
        self.assertEqual(2*g["leftIntegral"]+g["quadraticVariation"],p[-1]**2);self.assertEqual(g["rightIntegral"]-g["leftIntegral"],g["quadraticVariation"])
    def test_increments(self):
        data=fixture("dyadic-increments.tsv");self.assertEqual(len(data),72)
        for line in data:
            d,b,p,q,v,w=line.split("\t");g=dyadic_increment_certificate(seq(d),int(b));self.trace(g["fine"],seq(p),seq(v));self.trace(g["coarse"],seq(q),seq(w));self.assertEqual(g["fine"]["path"][-1],g["coarse"]["path"][-1])
        g=dyadic_increment_certificate([8192]*4096,4096);self.assertEqual(g["coarse"]["quadraticVariation"],33554432**2);self.assertEqual(g["fine"]["twiceMidpointIntegral"],g["coarse"]["twiceMidpointIntegral"])
    def test_gbm(self):
        data=fixture("paired-gbm.tsv");self.assertEqual(len(data),70)
        for line in data:
            p,d,fe,fm,ce,cm,z=line.split("\t");x,m,s,t,b=seq(p);g=paired_gbm_dyadic(x,m,s,t,seq(d),b);want=fl(z)
            for a,w in [(g["fine"]["euler"],fl(fe)),(g["fine"]["milstein"],fl(fm)),(g["coarse"]["euler"],fl(ce)),(g["coarse"]["milstein"],fl(cm))]:
                self.assertEqual(len(a),len(w))
                for v,u in zip(a,w):self.close(v,u)
            self.close(g["exactFinal"],want[0]);self.assertEqual([g["time"],g["terminalBrownian"],g["logGrowth"]],want[1:])
    def test_importance(self):
        data=fixture("dyadic-importance.tsv");self.assertEqual(len(data),77)
        for line in data:
            y,w,o,s,e,m,v,se=line.split("\t");g=dyadic_importance_estimate(seq(y),seq(w))
            self.assertEqual([g["ordinary"],g["selfNormalized"],g["effectiveSize"],g["meanWeight"]],[seq(o),None if s=="-" else seq(s),None if e=="-" else seq(e),seq(m)])
            self.close(g["sampleVariance"],None if v=="-" else float(v));self.close(g["standardError"],None if se=="-" else float(se))
    def test_guards(self):
        for a in [[],[8193],[-8193],[True],[.5],[0]*4097]:self.assertRaises(ValueError,dyadic_increment_certificate,a,1)
        for b in [0,3,5,1.5,True]:self.assertRaises(ValueError,dyadic_increment_certificate,[0,1,2,3],b)
        for a in [[-1,0,0,1],[1000001,0,0,1],[1,2049,0,1],[1,0,-1,1],[1,0,2049,1],[1,0,0,0],[1,0,0,1025],[True,0,0,1]]:self.assertRaises(ValueError,paired_gbm_dyadic,*a,[0],1)
        for m,s,t,d,b in [(0,0,1024,[0]*65,1),(0,2048,1,[8192]*512,1),(0,2048,1,[-8192]*512,1),(0,2048,1,[8192]*256+[-8192]*256,256),(-2047,0,512,[0]*128,1)]:self.assertRaises(ValueError,paired_gbm_dyadic,1024,m,s,t,d,b)
        for y,w in [([],[]),([0],[0,1]),([8193],[1]),([0],[-1]),([0],[8193]),([True],[1]),([0],[True]),([.5],[1]),([0]*129,[1]*129)]:self.assertRaises(ValueError,dyadic_importance_estimate,y,w)
        self.assertGreater(dyadic_importance_estimate([8192,8192,8191],[8192]*3)["sampleVariance"],0)
        self.assertEqual(paired_gbm_dyadic(1024,0,1024,1024,[-1024,1024],2)["fine"]["euler"][1],0)
