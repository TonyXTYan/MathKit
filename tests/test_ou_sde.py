import unittest,math
from fractions import Fraction as F
from pathlib import Path
from python import ou_sde as P
ROWS=[l.split("\t") for p in sorted(Path(__file__).parent.glob("ou-reference-fixtures-*.tsv")) for l in p.read_text().splitlines() if not l.startswith("#")]
def ns(s):return [None if x=="null" else float(x) for x in s.split(",")]
def co(a):return [a[k] for k in ("h","decay","relaxation","c","v","s","integralVariance","covariance","conditionalVariance")]
def fb(r):return [r["fine"]["increments"],r["fine"]["path"],[r["fine"]["quadraticVariation"]],r["coarse"]["increments"],r["coarse"]["path"],[r["coarse"]["quadraticVariation"]]]
def fp(r):return [*fb(r["brownian"]),r["fine"]["integrals"],r["fine"]["exact"],r["fine"]["euler"],r["coarse"]["integrals"],r["coarse"]["exact"],r["coarse"]["euler"]]
class OuTests(unittest.TestCase):
    def near(self,a,b,rel=False):
        if b is None:self.assertIsNone(a)
        else:self.assertIsNotNone(a);self.assertLessEqual(abs(a-b),2e-11*(max(1e-300,abs(b)) if rel else max(1,abs(b))),(a,b))
    def cmp(self,a,b,rel=False):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.near(x,y,rel)
    def all(self,a,b):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.cmp(x,ns(y))
    def test_oracle(self):
        for t,*a in ROWS:
            if t=="C":self.cmp(co(P.ou_coefficients(*map(float,a[:2]))),ns(a[2]),True)
            elif t=="M":
                r=P.ou_moments(*map(float,a[:5]));self.near(r["mean"],float(a[5]));self.near(r["variance"],float(a[6]),True)
            elif t=="S":
                r=P.ou_coupled_step(*map(float,a[:7]));e=ns(a[7]);self.near(r["dw"],e[0],True);self.near(r["integral"],e[1],True);self.near(r["exact"],e[2],0<abs(e[2])<1e-6);self.near(r["euler"],e[3])
            elif t=="B":self.all(fb(P.brownian_trace(ns(a[0]),float(a[1]),int(a[2]))),a[3:])
            elif t=="R":
                r=P.seeded_brownian(int(a[0]),int(a[1]),float(a[2]),int(a[3]));self.assertEqual(r["seed"],int(a[4]));self.cmp(r["normals"],ns(a[5]));self.all(fb(r),a[6:])
            elif t=="P":self.all(fp(P.coupled_ou_path(*map(float,a[:5]),ns(a[6]),ns(a[7]),int(a[5]))),a[8:])
            elif t=="T":
                r=P.seeded_ou_path(*map(float,a[:5]),*map(int,a[5:8]));self.assertEqual(r["seed"],int(a[8]));self.cmp(r["normals"],ns(a[9]));self.cmp(r["bridges"],ns(a[10]));self.all(fp(r),a[11:])
            elif t=="E":
                r=P.ou_ensemble(*map(float,a[:5]),int(a[5]),int(a[6]),list(map(int,a[7].split(","))),int(a[8]));self.assertEqual(r["seed"],int(a[9]));self.cmp([r[k] for k in ("exactMean","exactVariance","sampleMean","sampleVariance","sampleMeanSe")],ns(a[10]))
                e=ns(a[11])
                for j,l in enumerate(r["levels"]):
                    for i,k in enumerate(("block","dt","strongRmse","meanError","weakSe","rmseSe")):
                        v=e[6*j+i]
                        if k=="rmseSe" and v is None and l["strongRmse"]<2e-13 and l[k] is not None:self.assertLess(l[k],2e-13)
                        else:self.near(l[k],v)
            elif t=="G":
                r=P.gbm_drift_conversion(float(a[0]),float(a[1]),a[2]);self.cmp([r[k] for k in ("itoDrift","stratonovichDrift","correction")],ns(a[3]),True)
    def test_coupling_replay_guards(self):
        a=P.ou_coefficients(2.**-40,2.**-20);self.assertGreater(a["s"],0);self.assertGreater(a["conditionalVariance"],0)
        s=P.ou_coupled_step(0,2.**-40,0,1,2.**-20,0,1);self.assertEqual(s["dw"],0);self.assertGreater(s["integral"],0);self.near(s["exact"],s["integral"],True)
        b=P.seeded_brownian(42,16,1/16,4);p=P.seeded_brownian(42,8,1/16,2);q=P.seeded_brownian(p["seed"],8,1/16,2);self.assertEqual(b["fine"]["path"][-1],b["coarse"]["path"][-1]);self.assertEqual(p["normals"]+q["normals"],b["normals"]);self.assertEqual(q["seed"],b["seed"])
        r=P.seeded_ou_path(1,2,3,.5,1/16,42,16,4);p=P.seeded_ou_path(1,2,3,.5,1/16,42,8,2);q=P.seeded_ou_path(p["exactFinal"],2,3,.5,1/16,p["seed"],8,2);self.assertEqual(p["normals"]+q["normals"],r["normals"]);self.assertEqual(p["bridges"]+q["bridges"],r["bridges"]);self.assertEqual(q["seed"],r["seed"]);self.assertEqual(q["exactFinal"],r["exactFinal"]);self.near(r["coarseExactFinal"],r["exactFinal"])
        large=P.seeded_ou_path(1e6,0,0,1000,1,1000,1,1);self.assertGreater(large["exactFinal"],1e6);nxt=P.seeded_ou_path(large["exactFinal"],0,0,1000,1,large["seed"],1,1);whole=P.seeded_ou_path(1e6,0,0,1000,1,1000,2,1);self.assertEqual(nxt["exactFinal"],whole["exactFinal"]);self.assertEqual(nxt["seed"],whole["seed"])
        v=P.ou_ensemble(1e6,0,0,1e-10,1,42,1,[1],32);vals=[];seed=42
        for _ in range(32):
            r=P.seeded_ou_path(1e6,0,0,1e-10,1,seed,1,1);seed=r["seed"];vals.append(F(r["exactFinal"]))
        mean=sum(vals)/len(vals);var=sum((x-mean)**2 for x in vals)/(len(vals)-1);self.near(v["sampleVariance"],float(var),True);self.near(v["sampleVariance"],1.1790152152910665e-20,True)
        for sig in (1e-10,1e-11):
            r=P.ou_ensemble(1e6,1,0,sig,1,153,2,[2],16);q=[];seed=153
            for _ in range(16):
                p=P.seeded_ou_path(1e6,1,0,sig,1,seed,2,2);seed=p["seed"];q.append(F(p["coarse"]["euler"][-1]-p["exactFinal"])**2)
            m=sum(q)/len(q);var=sum((x-m)**2 for x in q)/(len(q)-1);se=math.sqrt(float(var)/len(q))/(2*math.sqrt(float(m)));self.near(r["levels"][0]["rmseSe"],se,True)
        for x,n in [(0.1,3),(math.nextafter(1e6,math.inf),5),(1e99,3)]:self.assertEqual(P.ou_ensemble(x,0,0,0,0,42,1,[1],n)["sampleMean"],x)
        zero=P.ou_ensemble(2,0,3,0,0,42,4,[1,4],2);self.assertEqual(zero["sampleVariance"],0);self.assertEqual(zero["levels"][0]["strongRmse"],0);self.assertIsNone(zero["levels"][0]["rmseSe"])
        for f,args in [(P.ou_coefficients,(-1,1)),(P.ou_coefficients,(1,2.**-21)),(P.ou_coefficients,(2.**-41,1)),(P.ou_coefficients,(64,2)),(P.ou_coupled_step,(0,1,0,1,.1,float('nan'),1)),(P.brownian_trace,([1,2,3],1,2)),(P.brownian_trace,([None],1,1)),(P.coupled_ou_path,(0,1,0,1,.1,[1],[1,2],1)),(P.ou_ensemble,(0,1,0,1,.01,42,64,[1],512)),(P.ou_ensemble,(0,1,0,1,.01,42,4,[1,1],1)),(P.ou_moments,(1e-200,1,0,1,1)),(P.gbm_drift_conversion,(1,1,'bad'))]:
            with self.assertRaises(ValueError):f(*args)
