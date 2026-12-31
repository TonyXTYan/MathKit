import pathlib,math,unittest
from fractions import Fraction as F
from python.csr_iterative import *
def vec(s):return list(map(float,s.split(','))) if s else []
def csr(a):
    ptr=[0];cc=[];vv=[]
    for row in a:
      for j,v in enumerate(row):
       if v!=0:cc.append(j);vv.append(v)
      ptr.append(len(vv))
    return dict(rows=len(a),cols=len(a[0]),rowPtr=ptr,columns=cc,values=vv)
class IterativeTests(unittest.TestCase):
 def test_fixture(self):
    for line in (pathlib.Path(__file__).parent/'fixtures-csr-iterative.txt').read_text().splitlines():
      k,n,p,c,v,b,re,mi,tol,pre,status,ref=line.split('|');n=int(n);m=dict(rows=n,cols=n,rowPtr=list(map(int,p.split(','))),columns=list(map(int,c.split(','))) if c else [],values=vec(v));rhs=vec(b)
      r=csr_gmres(m,rhs,int(re),int(mi),float(tol),pre) if k=='G' else csr_stationary(m,rhs,pre,int(mi),float(tol))
      if status=='converged':
       self.assertEqual(r['status'],status,line);x=vec(ref);self.assertLess(math.hypot(*[(v-w)/max(1e-300,math.hypot(*x)) for v,w in zip(r['solution'],x)]),2e-6)
       self.assertLessEqual(r['trace'][-1]['relativeResidual'],float(tol));self.assertEqual(r['matvecs'],(2 if k=='G' else 1)*r['iterations']);self.assertEqual(len(r['trace']),r['iterations']+1)
      else:self.assertNotEqual(r['status'],'converged',line)
      for i in range(n):
       q=float(F(rhs[i])-sum((F(m['values'][j])*F(r['solution'][m['columns'][j]]) for j in range(m['rowPtr'][i],m['rowPtr'][i+1])),F(0)))
       self.assertLessEqual(abs(r['residualVector'][i]-q),2e-15*max(1e-290,abs(q)))
      ar=r['arnoldi']
      if ar:
       V,Z,H=ar['basis'],ar['preconditionedBasis'],ar['hessenberg'];self.assertEqual(len(Z),len(H))
       scale=2.**math.floor(math.log2(max(map(abs,m['values']),default=0) or 1))
       for j,h in enumerate(H):
        av=[sum(m['values'][k]/scale*Z[j][m['columns'][k]] for k in range(m['rowPtr'][i],m['rowPtr'][i+1])) for i in range(n)]
        rec=[sum(h[i]*V[i][k] for i in range(min(len(h),len(V)))) for k in range(n)]
        self.assertLessEqual(math.hypot(*[a-b for a,b in zip(av,rec)]),2e-10*max(1e-200,math.hypot(*av)))
       for i,u in enumerate(V):
        for j,vv in enumerate(V[:i+1]):self.assertLess(abs(sum(x*y for x,y in zip(u,vv))-(1 if i==j else 0)),1e-9)
 def test_adverse(self):
    self.assertEqual(csr_matvec_real(csr([[1e100,1,-1e100],[0,.25,0]]),[1,1,1]),[1,.25])
    a=csr([[3]]);r=csr_gmres(a,[1],1,4,1e-12);self.assertEqual(r['status'],'converged');self.assertEqual(r['residualVector'],[2**-54])
    self.assertEqual(csr_gmres(csr([[0,0],[0,0]]),[0,0])['status'],'converged')
    self.assertEqual(csr_gmres(csr([[0,0],[0,0]]),[1,0])['status'],'breakdown')
    self.assertEqual(csr_gmres(csr([[1,1],[1,1]]),[2,2],2,20,1e-12)['status'],'converged')
    self.assertNotEqual(csr_gmres(csr([[1,1],[1,1]]),[1,2],2,20,1e-12)['status'],'converged')
    self.assertEqual(csr_gmres(csr([[1,0],[0,1]]),[1,2],2,0)['status'],'iterationLimit')
    self.assertEqual(csr_gmres(csr([[-3,0],[0,2]]),[1,2],2,20,1e-12,'diagonal')['status'],'converged')
    for f in (lambda:csr_gmres(csr([[0,1],[1,0]]),[1,2],2,20,1e-8,'diagonal'),lambda:csr_stationary(csr([[0,1],[1,0]]),[1,2]),lambda:csr_gmres(csr([[1e-20,1],[1,1]]),[1,2],2,20,1e-8,'diagonal'),lambda:canonical_real_csr(dict(a,values=[0])),lambda:canonical_real_csr(dict(a,values=[True])),lambda:csr_gmres(a,[1],True),lambda:csr_gmres(a,[1],1,1,0)):
      with self.assertRaises(ValueError):f()
