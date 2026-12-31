import unittest,math
from fractions import Fraction as R
from pathlib import Path
from python.integral_equations import fredholm_trapezoid as F,volterra_trapezoid as V
def arr(s):return list(map(float,s.split(',')))
def mat(s):return [arr(r) for r in s.split(';')]
def norm(a):return max(map(abs,a),default=0.)
def manufactured(n,causal):
 x=[i/n for i in range(n+1)];K=[[a+2*b+a*b for b in (x[:i+1] if causal else x)] for i,a in enumerate(x)]
 f=[]
 for v in x:
  e=v if causal else 1.;A=e+e*e/2+e**3/3;B=e*e/2+e**3/3+e**4/4;f.append(1+v+v*v-.125*(v*A+(2+v)*B))
 return K,f,[1+v+v*v for v in x]
class IntegralTests(unittest.TestCase):
 def near(self,a,b,scale,tol=5e-10):self.assertEqual(len(a),len(b));self.assertLessEqual(norm([x-y for x,y in zip(a,b)]),tol*max(scale,1e-300))
 def test_reference(self):
  count=0
  for p in sorted(Path('tests/fixtures').glob('integral-equations-*.tsv')):
   for l in p.read_text().splitlines():
    q=l.split('|');causal=q[0]=='V';T=float(q[1]);lam=float(q[2]);K=mat(q[3]);f=arr(q[4]);u=arr(q[5]);c=arr(q[6]);cq,cond=arr(q[7]);diag=arr(q[8]);z=(V if causal else F)(K,f,T,lam);count+=1
    self.assertTrue(z['resolved'],z.get('reason'));self.near(z['values'],u,norm(u));self.near(z['correction'],c,norm(c));self.near([z['contractionQ']],[cq],abs(cq));self.near([r[i] for i,r in enumerate(z['matrix'])],diag,norm(diag));self.assertGreaterEqual(z['conditionMetric'],cond*(1-1e-8))
    if not causal and z['weakIterations']==0 and z['conditionMetricKind']!='exact-identity':self.near([z['conditionMetric']],[cond],cond,1e-7)
    self.assertLessEqual(z['backwardResidual'],64*len(f)*2**-52);self.assertEqual(z['contractiveErrorIndicator'] is not None,cq<1-64*len(f)*2**-52)
    # Independent original exact rational equation evaluated at *returned* machine nodal values.
    U=list(map(R,z['values']));N=len(f)-1
    for i,row in enumerate(K):
     C=R(0) if causal and i==0 else R(lam)*R(T)/N*sum(R(v)*U[j]*(R(1,2) if j==0 or j==(i if causal else N) else 1) for j,v in enumerate(row));exact=float(U[i]-R(f[i])-C);actual=z['residual'][i]
     self.assertLessEqual(abs(exact-actual),max(2*math.ulp(exact),2*math.ulp(actual)))
  self.assertEqual(count,74)
 def test_refinement(self):
  for causal in [False,True]:
   prev=math.inf
   for n in [4,8,16,32,64]:
    K,f,ex=manufactured(n,causal);z=(V if causal else F)(K,f,1,.125);self.assertTrue(z['resolved']);er=norm([v-w for v,w in zip(z['values'],ex)]);self.assertGreater(prev,3.5*er);prev=er
   self.assertLess(prev,1e-4)
  prev=math.inf
  for n in [4,8,16,32,64]:
   z=V([[1.]*(i+1) for i in range(n+1)],[1.]*(n+1),1,.5);er=abs(z['values'][-1]-math.exp(.5));self.assertGreater(prev,3.5*er);prev=er
  self.assertLess(prev,1e-5)
 def test_guards(self):
  f=[1e99,1e-100,-1e99,0];K=[[1.]*4 for _ in f]
  for z in [F(K,f,1,0),V([r[:i+1] for i,r in enumerate(K)],f,1,0)]:self.assertEqual(z['values'],f);self.assertEqual(z['residualInfinity'],0)
  z=F([[1e-100]*5 for _ in range(5)],[1e100]*5,1,1e-100);self.assertTrue(z['resolved']);self.assertEqual(z['weakIterations'],3);self.assertFalse(z['correctionVisible']);self.near(z['correction'],[1e-100]*5,1e-100,2e-15);self.assertEqual(z['residualInfinity'],1e-100)
  k=[[0.]*3 for _ in range(3)];k[0][0]=2**-30;self.assertEqual(F(k,[1,1,1])['weakIterations'],3);k[0][0]=math.nextafter(2**-30,math.inf);self.assertEqual(F(k,[1,1,1])['weakIterations'],0);k[0][0]=2**-30;k[0][1]=1e-100;self.assertFalse(F(k,[1,1,1])['resolved'])
  self.assertFalse(F([[1.]*5 for _ in range(5)],[1]*5,1,1)['resolved']);k=[[0.]*(i+1) for i in range(5)];k[2][2]=8;self.assertFalse(V(k,[1]*5)['resolved'])
  for args in [(K,[1,1,1,1],1,1e-101),(K,[1,1,1],1,1),(K,[1,1,1,1],True,1)]:
   with self.assertRaises(ValueError):F(*args)
if __name__=='__main__':unittest.main()
