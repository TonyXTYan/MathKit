from pathlib import Path
import math,unittest
from python import chebyshev_green as P
ROWS=[l.split("\t") for f in sorted((Path(__file__).parent/"fixtures").glob("chebyshev-green-*.tsv")) for l in f.read_text().splitlines() if not l.startswith("#")]
def vec(s):return list(map(float,s.split(",")))
def mat(s):return [vec(r) for r in s.split(";")]
def norm(v):return max(map(abs,v)) or 1.
class ChebTests(unittest.TestCase):
    def near(self,x,y,s=1,t=2e-10):self.assertTrue(math.isfinite(x) and abs(x/s-y/s)<=t*max(1,abs(y/s)),(x,y,s,t))
    def relative(self,x,y):
        if y==0:self.assertEqual(x,0)
        else:self.assertLessEqual(abs(x-y),max(8*math.ulp(0.),2e-11*abs(y)),(x,y))
    def cmp(self,a,b,s,t):
        self.assertEqual(len(a),len(b))
        for x,y in zip(a,b):self.near(x,y,s,t)
    def test_fixtures(self):
        self.assertEqual(len(ROWS),282)
        for t,*a in ROWS:
            if t=="M":
                g=P.chebyshev_lobatto(int(a[0]));self.cmp(g["nodes"],vec(a[1]),1,2e-15)
                for m,s in [(g["D"],a[2]),(g["D2"],a[3])]:
                    for v,q in zip(m,mat(s)):self.cmp(v,q,1,2e-11)
            elif t=="D":
                r=P.chebyshev_differentiate(vec(a[2]),int(a[1]));q=vec(a[3]);self.cmp(r["derivative"],q,norm(q),2e-9)
            elif t=="B":
                N=int(a[0]);k=float(a[1]);l=float(a[2]);z=float(a[3]);r=P.chebyshev_dirichlet_bvp(vec(a[4]),l,z,k);q=vec(a[5]);self.assertTrue(r["resolved"],(r,a));self.cmp(r["values"],q,norm(q),2e-9);self.assertEqual((r["values"][0],r["values"][-1]),(l,z))
                self.assertTrue(r["conditionEstimate"]>=1-1e-12 and r["conditionIndicator"]<=1e-3 and r["backwardResidual"]<=64*(N+1)*math.ulp(1.) and r["equationResidual"]<=1e-7 and r["correctionVisibility"]<=1e-6 and r["boundaryLiftVisibility"]<=1e-6 and r["parentBackwardError"]<=64*(N-1)*math.ulp(1.));self.assertEqual(r["boundaryLayerNodes"],None if k==0 else sum(1+x<=1/k for x in r["nodes"][1:-1]));self.assertEqual(r["boundaryLayerWarning"],k>1 and r["boundaryLayerNodes"]<4)
            elif t=="G":self.relative(P.dirichlet_green(*map(float,a[:3])),float(a[3]))
            elif t=="J":
                r=P.green_derivative_jump(*map(float,a[:2]));q=vec(a[2]);self.relative(r["leftDerivative"],q[0]);self.relative(r["rightDerivative"],q[1]);self.near(r["jump"],-1.,1,2e-15)
            elif t=="L":self.relative(P.dirichlet_homogeneous_lift(*map(float,a[:4])),float(a[4]))
            else:self.fail(t)
    def test_guards(self):
        r=P.chebyshev_dirichlet_bvp([0,0,0],1,1,64);self.assertTrue(r["resolved"] and r["boundaryLayerWarning"] and r["equationResidual"]<1e-12);self.relative(P.dirichlet_homogeneous_lift(0,1,1,64),3.207621781097276e-28);self.assertGreater(r["values"][1],1e-4)
        a=P.chebyshev_dirichlet_bvp([0]*65,1,1,64);self.assertTrue(a["resolved"]);self.assertLess(abs(a["values"][32]-P.dirichlet_homogeneous_lift(0,1,1,64)),1e-10)
        self.cmp(P.chebyshev_differentiate([1e16,1e16+2,1e16+4],1)["derivative"],[2,2,2],1,1e-14);self.cmp(P.chebyshev_differentiate([1e16,1e16+2,1e16+4],2)["derivative"],[0,0,0],1,1e-14)
        self.relative(P.dirichlet_homogeneous_lift(1e-20,-1e100,1e100,1),8.509181282393215e79);self.relative(P.dirichlet_homogeneous_lift(1e-300,-1e100,1e100,2.**-200),1e-200);self.relative(P.dirichlet_homogeneous_lift(-1+2.**-52,0,1,64),7.31065873834045e-70)
        with self.assertRaises(ValueError):P.dirichlet_homogeneous_lift(.8071355071014369,1e100,-1.3538931752919413e55,64)
        self.assertFalse(P.chebyshev_dirichlet_bvp([0,1,0],1e100,1e100,0)["resolved"]);self.assertFalse(P.chebyshev_dirichlet_bvp([0]*5,1e16,1e16+2,0)["resolved"]);r=P.chebyshev_dirichlet_bvp([0,0,0],-1e100,1e100,0);self.assertTrue(r["resolved"]);self.assertEqual(r["values"],[-1e100,0,1e100])
        for f,args in [(P.chebyshev_lobatto,(1,)),(P.chebyshev_lobatto,(65,)),(P.chebyshev_differentiate,([1,2,3],3)),(P.chebyshev_dirichlet_bvp,([0,0,0],0,0,65)),(P.chebyshev_dirichlet_bvp,([0,1e-101,0],0,0,0)),(P.dirichlet_green,(1.0001,0,1)),(P.dirichlet_green,(0,0,2.**-201)),(P.green_derivative_jump,(1,1)),(P.dirichlet_homogeneous_lift,(0,math.inf,0,1))]:
            with self.assertRaises(ValueError):f(*args)
