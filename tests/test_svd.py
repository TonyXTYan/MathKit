import sys,unittest,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from svd import *
def flat(a):return [v for row in a for v in row]
def norm(a):return math.hypot(*a)
def dot(a,b):return sum(u*v for u,v in zip(a,b))
def col(a,j):return [r[j] for r in a]
def mag(a):return max([1e-300]+[abs(v) for v in a])
class SvdTests(unittest.TestCase):
    def near(self,a,b,scale,tol=5e-9):self.assertLessEqual(abs(a-b),tol*max(1e-300,abs(b),scale),(a,b,scale))
    def match(self,a,b,scale):
        self.assertEqual(len(a),len(b))
        for u,v in zip(a,b):self.near(u,v,scale)
    def orth(self,a,n):
        for i in range(n):
            for j in range(n):self.near(dot(col(a,i),col(a,j)),float(i==j),1,1e-10)
    def run_fixture(self,k,a,e):
        m,n=map(int,a[:2]);extra=2 if k in ("truncate","pca") else 1;start=2+extra
        x=[a[start+i*n:start+(i+1)*n] for i in range(m)];rest=a[start+m*n:];scale=norm(flat(x));j=0
        def take(n):
            nonlocal j;v=e[j:j+n];j+=n;return v
        def scalar():return take(1)[0]
        if k=="svd":
            r=small_svd(x,a[2]);self.assertEqual(r["rank"],scalar());want=take(n);spec=mag(want)
            self.match(r["singularValues"],want,spec);self.near(r["rankThreshold"],a[2]*r["singularValues"][0],spec)
            if r["rank"]:self.near(r["conditionEstimate"],r["singularValues"][0]/r["singularValues"][r["rank"]-1],1)
            else:self.assertIsNone(r["conditionEstimate"])
            self.orth(r["left"],r["rank"]);self.orth(r["right"],n)
            self.assertLess(r["sweeps"],64);self.near(r["orthogonalityError"],0,1,1e-10)
            for p in range(r["rank"]):
                for i in range(m):self.near(dot(x[i],col(r["right"],p)),r["left"][i][p]*r["singularValues"][p],spec,1e-10)
            res=norm([x[i][j]-sum(r["left"][i][p]*r["singularValues"][p]*r["right"][j][p] for p in range(r["rank"])) for i in range(m) for j in range(n)])
            self.near(r["residualNorm"],res,spec,1e-10);self.near(res,norm(want[r["rank"]:]),spec,1e-10)
        elif k=="truncate":
            r=truncated_svd(x,int(a[2]),a[3]);self.assertEqual(r["rank"],scalar());self.assertEqual(r["componentsUsed"],scalar())
            self.match(r["singularValues"],take(n),scale);self.near(r["residualNorm"],scalar(),scale);self.near(r["tailEnergy"],scalar(),scale*scale)
            self.near(norm([u-v for aa,bb in zip(x,r["matrix"]) for u,v in zip(aa,bb)]),r["residualNorm"],scale)
        elif k=="pca":
            r=principal_components(x,int(a[2]),a[3]);self.assertEqual(r["rank"],scalar());self.assertEqual(r["componentsUsed"],scalar())
            mean=take(n);cov=take(n*n);variance=take(n);ratio=take(n);res=scalar()
            self.match(r["mean"],mean,mag(mean));self.match(flat(r["covariance"]),cov,mag(cov))
            self.match(r["explainedVariance"],variance,mag(variance));self.match(r["explainedVarianceRatio"],ratio,1)
            self.near(r["residualNorm"],res,math.sqrt(m*max([0]+variance)));self.assertEqual(r["zeroVariance"],bool(scalar()))
            self.orth(r["components"],n);self.near(r["orthogonalityError"],0,1,1e-10)
            for j in range(n):
                for i in range(n):self.near(dot(r["covariance"][i],col(r["components"],j)),r["explainedVariance"][j]*r["components"][i][j],mag(cov),1e-9)
            self.near(sum(r["explainedVariance"]),sum(row[i] for i,row in enumerate(r["covariance"])),mag(variance))
        elif k=="fit":
            r=least_squares_fit(x,rest,a[2]);self.assertEqual(r["rank"],scalar());c=take(n);f=take(m);res=take(m);rn=scalar()
            self.match(r["coefficients"],c,mag(c));self.match(r["fitted"],f,mag(rest));self.match(r["residual"],res,mag(rest));self.near(r["residualNorm"],rn,norm(rest))
            sv=small_svd(x,a[2])
            for j in range(sv["rank"],n):self.near(dot(r["coefficients"],col(sv["right"],j)),0,mag(c),1e-10)
            self.near(norm(r["normalResidual"]),0,scale*norm(rest),1e-9)
        elif k=="step":
            r=least_squares_step(x,rest[:m],rest[m:],a[2]);self.match(r["gradient"],take(n),max(1,mag(r["gradient"])))
            self.match(r["next"],take(n),max(1,mag(r["next"])));self.near(r["loss"],scalar(),1);self.near(r["nextLoss"],scalar(),1)
            safe=scalar()
            if safe==-1:self.assertIsNone(r["safeMaxRate"])
            else:self.near(r["safeMaxRate"],safe,safe)
            self.assertEqual(r["safeStep"],bool(scalar()))
            if r["safeStep"]:self.assertLessEqual(r["nextLoss"],r["loss"]+1e-12)
    def test_fixtures(self):
        for line in (Path(__file__).parent/"linear-algebra/svd-fixtures.txt").read_text().splitlines():
            k,a,e=line.split("|");self.run_fixture(k,list(map(float,a.split(","))),list(map(float,e.split(","))))
    def test_descent(self):
        s=small_svd([[1,0],[0,1e-10]]);self.assertEqual(s["rank"],2);self.near(s["singularValues"][1],1e-10,1e-10,1e-12)
        self.assertEqual(small_svd([[1,0],[0,1e-13]])["rank"],1)
        r=least_squares_fit([[1,2],[2,4],[3,6]],[1,2,3]);self.match(r["coefficients"],[.2,.4],1)
        a=[[1,1],[1,2],[1,3]];b=[3,5,7];w=[0,0];prev=math.inf
        for _ in range(1000):
            r=least_squares_step(a,b,w,.15);self.assertLessEqual(r["nextLoss"],r["loss"]+1e-12);self.assertLessEqual(r["loss"],prev+1e-12);prev=r["loss"];w=r["next"]
        self.match(w,[1,2],1)
        r=least_squares_step(a,b,[0,0],1);self.assertGreater(r["nextLoss"],r["loss"])
    def test_domain(self):
        for fun,args in [(small_svd,([],)),(small_svd,([[1,2]],)),(small_svd,([[1],[2,3]],)),
                         (small_svd,([[float("nan")]],)),(small_svd,([[1e101]],)),(small_svd,([[1e-101]],)),
                         (small_svd,([[1]],1e-13)),(truncated_svd,([[1]],2)),(principal_components,([[1]],1)),
                         (least_squares_fit,([[1]],[])),(least_squares_step,([[1]],[1],[0],-1)),
                         (least_squares_step,([[1e-101]],[0],[0],0)),(least_squares_step,([[1e100]],[1],[1e100],1))]:
            with self.assertRaises(ValueError):fun(*args)
        p=principal_components([[1e16,0],[1e16+2,2],[1e16+4,4]],1)
        self.match(flat(p["covariance"]),[4,4,4,4],4);self.assertEqual(p["rank"],1)
        p=principal_components([[2,3],[2,3]],1);self.assertTrue(p["zeroVariance"]);self.assertEqual(p["rank"],0)
    def test_cancellation(self):
        from itertools import permutations
        a=[[1],[1],[1]];z=1e100
        for b in permutations([z,1,-z]):
            f=least_squares_fit(a,b);g=least_squares_step(a,b,[0],.5)
            self.near(f["coefficients"][0],1/3,1/3,1e-14);self.near(f["normalResidual"][0],0,1,1e-14)
            self.near(g["gradient"][0],-1/3,1/3,1e-14);self.near(g["next"][0],1/6,1/6,1e-14)
            p=principal_components([[v] for v in b],1)
            self.near(p["mean"][0],1/3,1/3,1e-14);self.near(p["scores"][b.index(1)][0],2/3,2/3,1e-14)
            self.assertEqual(p["reconstructed"],[[v] for v in b]);self.assertEqual(p["residualNorm"],0)
        g=least_squares_step(a,[z,0,-z],[1],.5);self.assertEqual(g["gradient"],[1]);self.assertEqual(g["next"],[.5])
        d=2.**-27;h=least_squares_step([[1+d],[1]],[1-d,-1],[0],.5)
        self.near(h["gradient"][0],2.**-55,2.**-55,1e-14);self.near(h["next"][0],-2.**-56,2.**-56,1e-14)
        p=principal_components([[z,0],[1,1],[-z,0]],2)
        self.near(p["covariance"][0][1],1/3,1/3,1e-14);self.near(p["covariance"][1][0],1/3,1/3,1e-14);self.assertEqual(p["reconstructed"][1][0],1)
        self.assertEqual(principal_components([[1e16],[1e16+2]],1)["reconstructed"],[[1e16],[1e16+2]])
        self.near(small_svd([[z,0],[0,1e-300]])["residualNorm"],1e-300,1e-300,1e-14)
        with self.assertRaisesRegex(ValueError,"Under-resolved"):least_squares_step([[1]],[1e-300],[0],1)
if __name__=="__main__":unittest.main()
