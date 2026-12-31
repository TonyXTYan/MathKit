import unittest
from pathlib import Path
from python.solver_differentiation import differentiate_linear_solve as d
def nums(s):return list(map(float,s.split(',')))
def flat(A):return [v for r in A for v in r]
class TestSolverAD(unittest.TestCase):
 def check(self,a,b,ind):
  for x,y,e in zip(a,b,ind):self.assertLessEqual(abs(x-y),max(2e-12*abs(y),e))
 def test_fixtures(self):
  for k in range(1,4):
   for line in (Path(__file__).parent/f'solver-differentiation-{k}.txt').read_text().splitlines():
    a=line.split('|');n=int(a[0])
    def M(s):
     v=nums(s);return [v[i*n:(i+1)*n] for i in range(n)]
    r=d(M(a[1]),nums(a[2]),nums(a[3]),M(a[4]),nums(a[5]))
    for i,key in [(6,'primal'),(7,'adjoint'),(8,'tangent'),(9,'adjointTangent')]:
     p=r[key];self.check(p['x'],nums(a[i]),[p['error']]*n)
    self.check(flat(r['gradientA']),nums(a[10]),flat(r['gradientAAbsoluteIndicators']));self.check(flat(r['hessianVectorA']),nums(a[11]),flat(r['hessianVectorAAbsoluteIndicators']))
    self.check([r['objective']['value'],r['directionalObjective']['value']],[float(a[12]),float(a[13])],[r['objective']['absoluteIndicator'],r['directionalObjective']['absoluteIndicator']]);self.assertLessEqual(abs(r['dualResidual']),r['dualAbsoluteIndicator']+1e-300)
 def test_guards(self):
  for a in [([[1,2]],[1],[1],[[1]],[1]),([[0]],[1],[1],[[1]],[1]),([[1,0],[0,1e-8]],[1,1],[1,1],[[0,0],[0,0]],[0,0]),([[2]],[2],[1],[[1]],[1]),([[1]],[True],[1],[[1]],[1]),([[1e-51]],[1],[1],[[1]],[1])]:
   with self.assertRaises(ValueError):d(*a)
  r=d([[1,0],[0,1]],[0,0],[0,0],[[0,0],[0,0]],[0,0]);self.assertEqual(r['tangent']['x'],[0,0]);self.assertEqual(flat(r['hessianVectorA']),[0]*4)
