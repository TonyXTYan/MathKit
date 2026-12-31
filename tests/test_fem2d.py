import unittest,math
from pathlib import Path
from python.fem2d import fem2d_solve,fem2d_assemble
def arr(s):return list(map(float,s.split(',')))
def norm(a):return max(map(abs,a),default=0.)
class Fem2DTests(unittest.TestCase):
 def near(self,a,b,s):self.assertEqual(len(a),len(b));self.assertLessEqual(norm([v-w for v,w in zip(a,b)]),5e-10*max(s,1e-200))
 def test_reference(self):
  count=0
  for p in sorted(Path('tests/fixtures').glob('fem2d-*.tsv')):
   for line in p.read_text().splitlines():
    q=line.split('|');nx,ny,d=map(int,(q[0],q[1],q[4]));lx,ly=map(float,q[2:4]);t,src,bc,b,u,w,r,diag,k0,b0,ener=map(arr,q[5:])
    z=fem2d_solve(nx,ny,lx,ly,t,src,bc,d);self.assertTrue(z['resolved'],z.get('reason'));count+=1
    for a,v,s in [(z['load'],b,norm(b)),(z['values'],u,norm(u)),(z['correction'],w,norm(w)),(z['residual'],r,max(norm(r),norm(b),norm(u))),([row[i] for i,row in enumerate(z['K'])],diag,norm(diag)),([v for row in z['local'][0]['stiffness'] for v in row],k0,norm(k0)),(z['localLoad'][0],b0,max(norm(b0),norm(b))),([z[k] for k in ['energy','elasticEnergy','externalWork','variationEnergy','work']],ener,norm(ener))]:self.near(a,v,s)
    self.assertEqual(z['energyGapPrediction'],z['variationEnergy'])
  self.assertEqual(count,72)
 def test_guards_refinement(self):
  z=fem2d_solve(2,2,1,1,[1,0,1],[-8,8,-8,0,0,0,0,0,0],[1e100,0,0]);self.assertEqual((z['energy'],z['externalWork'],z['energyGapPrediction']),(0,0,0))
  z=fem2d_solve(2,3,1,2,[1,0,1],[0]*12,[1e99,0,0]);self.assertEqual(z['values'],[1e99]*12);self.assertEqual(z['energy'],0)
  for d in range(3):
   last=math.inf
   for n in [2,4,6,8,10]:
    ex=[math.sin(math.pi*i/n)*math.sin(math.pi*j/n) for j in range(n+1) for i in range(n+1)];v=fem2d_solve(n,n,1,1,[1,0,1],[2*math.pi**2*x for x in ex],[0,0,0],d);self.assertTrue(v['resolved']);er=norm([x-y for x,y in zip(v['values'],ex)]);self.assertLess(er,last);last=er
   self.assertLess(last,.06)
  for args in [(2,2,1,1,[1,1,1],[1]*9),(11,2,1,1,[1,0,1],[]),(True,2,1,1,[1,0,1],[]),(2.0,2,1,1,[1,0,1],[1]*9)]:
   with self.assertRaises(ValueError):fem2d_assemble(*args)
  self.assertFalse(fem2d_solve(2,2,1,1,[1,0,1],[1]*9,[1e100,0,0])['resolved'])
if __name__=='__main__':unittest.main()
