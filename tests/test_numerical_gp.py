from pathlib import Path
import math,unittest
from python import numerical_gp as P
ROWS=[l.split("\t") for f in sorted((Path(__file__).parent/"fixtures").glob("numerical-gp-*.tsv")) for l in f.read_text().splitlines() if not l.startswith("#")]
def vec(s):return list(map(float,s.split(",")))
def mat(s):return [vec(r) for r in s.split(";")]
class NumericalGPTests(unittest.TestCase):
    def near(self,x,y,s=1,tol=3e-8):self.assertTrue(math.isfinite(x) and abs(x/s-y/s)<=tol*max(1,abs(y/s)),(x,y,s,tol))
    def kn(self,x,y):
        if y==0:self.assertEqual(x,0)
        else:self.assertLessEqual(abs(x-y),max(8*math.ulp(0.),2e-11*abs(y)),(x,y))
    def cmp(self,a,b,s,tol):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.near(x,y,s,tol)
    def test_fixtures(self):
        self.assertEqual(len(ROWS),285);accepted=refused=0
        for t,*a in ROWS:
            kind=a[0];l=float(a[1]);v=float(a[2]);s=math.sqrt(v)
            if t=="K":
                r=P.covariance_kernel(mat(a[3]),mat(a[4]),kind,l,v)
                for row,q in zip(r,mat(a[5])):
                    for x,y in zip(row,q):self.kn(x,y)
            elif t in ("C","G"):
                r=P.gaussian_process_condition(mat(a[4]),vec(a[5]),mat(a[6]),kind,l,v,float(a[3]))
                if t=="G":self.assertFalse(r["resolved"],a);refused+=1;continue
                self.assertTrue(r["resolved"],(r,a));accepted+=1;tol=max(3e-8,2e-12*max(abs(x/s) for x in vec(a[5])));self.cmp(r["mean"],vec(a[7]),s,tol)
                q=mat(a[8])
                for row,z in zip(r["latentCovariance"],q):self.cmp(row,z,v,2e-10)
                for i,z in enumerate(q):
                    if z[i]>0:self.assertLessEqual(abs(r["latentVariance"][i]/z[i]-1),2e-5)
                    else:self.assertEqual(r["latentVariance"][i],0)
                self.cmp(r["observationVariance"],vec(a[9]),v,2e-10);self.near(r["logMarginalLikelihood"],float(a[10]),1,2e-7)
                self.assertGreater(r["minPivotRelative"],0)
                self.assertLessEqual(max(r["solveResidual"],r["reconstructionResidual"]),64*len(mat(a[4]))*math.ulp(1.))
                self.assertLessEqual(max(r[k] for k in ("varianceSensitivity","conditionIndicator","meanSensitivity","likelihoodSensitivity")),1e-3)
            elif t=="P":
                r=P.gaussian_prior_draw(mat(a[3]),kind,l,v,vec(a[4]));self.assertTrue(r["resolved"]);self.cmp(r["draw"],vec(a[5]),s,3e-8)
            elif t=="S":
                r=P.gaussian_posterior_draw(mat(a[4]),vec(a[5]),mat(a[6]),kind,l,v,float(a[3]),vec(a[7]));self.assertTrue(r["resolved"]);self.cmp(r["draw"],vec(a[8]),s,3e-8)
            else:self.fail(t)
        self.assertGreater(accepted,100);self.assertGreaterEqual(refused,15)
    def test_guards(self):
        for y in (1,1e6):self.assertFalse(P.gaussian_process_condition([[0],[0]],[y,-y],[[1]],"rbf",1,1,2.**-40)["resolved"])
        r=P.gaussian_process_condition([[0],[0]],[1e6,-1e6],[[1]],"rbf",1,1,1e-4);self.assertTrue(r["resolved"]);self.assertLess(abs(r["mean"][0]),1e-5)
        for k,d in [("rbf",40),("matern12",800)]:
            self.kn(P.covariance_kernel([[0]],[[d]],k,1,1e100)[0][0],3.667874584177687e-248);self.assertFalse(P.gaussian_process_condition([[0]],[1],[[d]],k,1,1e100,1e99)["resolved"])
        self.assertFalse(P.gaussian_prior_draw([[0],[0]],"rbf",1,1,[0,1])["resolved"]);self.assertFalse(P.gaussian_posterior_draw([[0]],[1],[[0],[0]],"rbf",1,1,.1,[0,1])["resolved"])
        r=P.gaussian_process_condition([[0]],[0],[[0]],"linear",1,1,1);self.assertTrue(r["resolved"]);self.assertEqual(r["mean"],[0]);self.assertEqual(r["latentVariance"],[0]);self.assertEqual(r["observationVariance"],[1])
        self.assertFalse(P.gaussian_prior_draw([[0]],"linear",1,1,[0])["resolved"])
        for f,args in [(P.covariance_kernel,([[0]],[[0,1]],"rbf",1,1)),(P.covariance_kernel,([[2.**-201]],[[1]],"linear",1,1)),(P.gaussian_process_condition,([[0]],[1],[[0]],"rbf",1,1,0)),(P.gaussian_process_condition,([[0]],[1],[[0]],"rbf",1,1,2.**-41)),(P.gaussian_process_condition,([[0]],[2.**-201],[[0]],"rbf",1,1,1)),(P.gaussian_process_condition,([[True]],[1],[[0]],"rbf",1,1,1)),(P.gaussian_posterior_draw,([[0],[0]],[1,-1],[[1]],"rbf",1,1,2.**-40,[])),(P.gaussian_prior_draw,([[0]],"rbf",1,1,[math.inf]))]:
            with self.assertRaises(ValueError):f(*args)
